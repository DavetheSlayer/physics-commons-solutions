# Spatial Localization, Differentiable-Vertex Decoupling, and Adjoint Rigidity for Finite Three-Material Fourier Rectifiers (PC-91199)

> **Revision 2 (2026-12-28).** In answer to the maintainer's review: the former Theorem 5 (an unproved if-and-only-if "Exact Conditional Reduction") is withdrawn and replaced by Remark 5, a list of necessary conditions alongside the tight-rod criterion of Zhang and Cui [1, Section 6] (Section 7). The six-rod rational bridge is no longer listed as a result: the note [3, Section 5] already gives a six-rod bridge with the same connections and materials and the larger ratio $12019756/2676103$, and our example is an instance of [1, Sections 12-14]; it is kept only as an illustration of Theorem 1 (Section 6). Theorems 1-4 are unchanged. See REVISIONS.md.

## 1. Problem Setup and Stretched-Coordinate Model

We study Physics Commons problem **PC-91199** (Zhang and Cui, 2026 [1]): given a finite connected undirected graph $G = (V, E)$ with distinct terminals $H, D \in V$ (parallel edges allowed), each rod $e = ij \in E$ carries a finite geometry factor $g_e > 0$ and one material $a_e \in \{A, B, C\}$. On the normalized physical temperature intervals $[0, 16/21)$, $[16/21, 17/21)$, $[17/21, 1]$, the scalar conductivities (from Lv/Lyu [2, Appendix C, (43)]) are
$$
k_A = (1, 1, 1), \qquad k_B = (1, 64, 1), \qquad k_C = (1, 64, 64).
$$
With primitives $K_a(\theta) = \int_0^\theta k_a(t)\,dt$, the steady-state current out of $i$ along rod $e = ij$ is $g_e [K_{a_e}(\theta_i) - K_{a_e}(\theta_j)]$. Every free junction $i \in V_{\text{free}} := V \setminus \{H, D\}$ has zero net outgoing current in both the forward experiment $(\theta_H, \theta_D) = (1, 0)$ (yielding hot-terminal current $I_+ > 0$) and the reverse experiment $(\theta_H, \theta_D) = (0, 1)$ (yielding hot-terminal current $I_- > 0$). Let $R_m$ be the supremum of $I_+ / I_-$ over all networks with at most $m$ rods, and $R_* = \sup_{m \ge 1} R_m$. The open problem asks whether $R_m = R_*$ for some finite $m \ge 1$.

### Stretched Coordinates

Following Zhang and Cui [1, Section 11], map the physical temperature knots $0, 16/21, 17/21, 1$ piecewise-linearly to $0, 1, 2, 3$, denoting the forward and reverse stretched temperatures of vertex $i$ by $X_i = (u_i, v_i) \in [0, 3]^2$. Then $H = (3, 0)$ and $D = (0, 3)$, and
$$
21 K_a(\theta) = b_a L_a(x),
$$
where $L_a(0) = 0$, $L_a(3) = 21$, and the piecewise-constant slopes $(p_a(1), p_a(2), p_a(3))$ of $L_a$ on $[0, 1], [1, 2], [2, 3]$ together with the positive scale factors $b_a$ are:

| Material $a$ | Slope on $[0,1]$ | Slope on $[1,2]$ | Slope on $[2,3]$ | Scale $b_a$ |
| :--- | :---: | :---: | :---: | :---: |
| $A$ | $16$ | $1$ | $4$ | $1$ |
| $B$ | $4$ | $16$ | $1$ | $4$ |
| $C$ | $1$ | $4$ | $16$ | $16$ |

Note the exact $\mathbb{Z}_3$ cyclic shift symmetry of the slope rows. Write $U_a(u, v) := (b_a L_a(u), b_a L_a(v)) \in [0, 21 b_a]^2$. The open temperature square $(0, 3)^2$ is partitioned by the four knot lines $\mathcal{K} := (\{1, 2\} \times [0, 3]) \cup ([0, 3] \times \{1, 2\})$ into nine open unit rectangles
$$
R_{ij} := (i - 1, i) \times (j - 1, j), \qquad i, j \in \{1, 2, 3\}.
$$
On each $R_{ij}$, define the slope ratio $\rho_a(i, j) := p_a(i) / q_a(j)$ (where $q_a(j) = p_a(j)$):

| Rectangle | $\rho_A$ | $\rho_B$ | $\rho_C$ | $\rho_{\min}$ | $\rho_{\max}$ | $\rho_{\max}/\rho_{\min}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $R_{11}, R_{22}, R_{33}$ | $1$ | $1$ | $1$ | $1$ | $1$ | $1$ |
| $R_{12}$ | $16$ | $1/4$ | $1/4$ | $1/4$ | $16$ | $64$ |
| $R_{13}$ | $4$ | $4$ | $1/16$ | $1/16$ | $4$ | $64$ |
| $R_{23}$ | $1/4$ | $16$ | $1/4$ | $1/4$ | $16$ | $64$ |
| $R_{21}$ | $1/16$ | $4$ | $4$ | $1/16$ | $4$ | $64$ |
| $R_{31}$ | $1/4$ | $1/4$ | $16$ | $1/4$ | $16$ | $64$ |
| $R_{32}$ | $4$ | $1/16$ | $4$ | $1/16$ | $4$ | $64$ |

In every off-diagonal rectangle $R_{ij}$ ($i \ne j$), $\rho_a(i, j)$ takes exactly two values with universal contrast $\rho_{\max} / \rho_{\min} = 64$, and their product $\rho_{\min} \rho_{\max} \in \{1/4, 4\}$ is a perfect rational square.

### Exact Duality Background

We recall from Zhang and Cui [1, Sections 6-9] that for every $s > 0$, $R_* \le s$ if and only if there exists a bounded function $Z = (F, G) : [0, 3]^2 \to [0, 1] \times [0, s]$ with $Z(H) = (1, s)$, $Z(D) = (0, 0)$, and
$$
(U_a(X) - U_a(Y)) \cdot (Z(X) - Z(Y)) \le 0 \qquad \forall a \in \{A, B, C\},\; \forall X, Y \in [0, 3]^2. \tag{D}
$$
If a finite network $\mathcal{N}$ attains $R_*$, then after merging any vertex with terminal temperatures into $H$ or $D$ and deleting loops and dead components:
1. Every remaining free vertex $X \in V_{\text{free}}$ lies in the open square $(0, 3)^2$.
2. Every rod $e = X_0 X_1$ of material $a$ in $\mathcal{N}$ is tight for every optimal dual $Z$: $(U_a(X_1) - U_a(X_0)) \cdot (Z(X_1) - Z(X_0)) = 0$.
3. There exists a single optimal dual $Z$ strictly inside the box at every free vertex: $Z(X) \in (0, 1) \times (0, R_*)$ for all $X \in V_{\text{free}}$ [1, Section 8].
4. **Tight-Rod Interpolation** [1, Section 9]: along any tight rod $e = X_0 X_1$ of material $a$, defining $X_t \in [0, 3]^2$ by $U_a(X_t) = (1 - t) U_a(X_0) + t U_a(X_1)$ and $Z_t = (1 - t) Z(X_0) + t Z(X_1)$, whenever $t \in (0, 1)$ and $X_t \in (0, 3)^2$, replacing $Z(X_t)$ by $Z_t$ preserves (D) against all $W \in [0, 3]^2$ and all materials $c \in \{A, B, C\}$.

The currently known bracket is $4.505700091365 < R_* \le 2376764509277 / 526300000000 < 4.51598805$ [1, 3, 4], while every two-material or series-parallel network satisfies $I_+ / I_- \le 4$ [3].

---

## 2. Theorem 1: Exact Two-Valued Step-Potential Barrier and Spatial Localization of Super-4 Rectification

**Theorem 1 (Spatial Localization of Super-4 Networks).**
For each $a \in \{A, B, C\}$, define the strictly increasing functional $\Phi_a(u, v) := L_a(u) + 4 L_a(v)$ on $[0, 3]^2$, with threshold constants $(c_A, c_B, c_C) := (84, 84, 21)$. Define the closed regions
$$
S_- := \{X \in [0, 3]^2 : \Phi_a(X) \le c_a \text{ for all } a \in \{A, B, C\}\},
$$
$$
S_+ := \{X \in [0, 3]^2 : \Phi_a(X) \ge c_a \text{ for all } a \in \{A, B, C\}\}.
$$
Then:
1. Every finite network $\mathcal{N}$ whose steady-state free vertices all lie in $S_- \cup S_+$ satisfies $I_+ / I_- \le 4$.
2. Six full closed rectangles lie completely inside $S_- \cup S_+$:
   $$
   \overline{R_{11}}, \overline{R_{12}}, \overline{R_{21}} \subset S_-, \qquad \overline{R_{23}}, \overline{R_{33}} \subset S_+, \qquad \overline{R_{22}} \subset S_- \cup S_+.
   $$
   On $\overline{R_{22}}$, all three threshold curves coincide identically as the single line $u + 4v = 9$.
3. Every point of the knot grid $\mathcal{K}$ except the single open segment $(11/4, 3) \times \{1\}$ lies inside $S_- \cup S_+$.
4. The complement $[0, 3]^2 \setminus (S_- \cup S_+)$ is the disjoint union of exactly three explicit polygons:
   - the open triangle $W_{13} := \{(u, v) \in (0, 1) \times (2, 3) : u + v < 3,\; u + 64(v - 2) > 1\} \subset R_{13}$ with vertices $(0, 129/64), (0, 3), (1, 2)$ and exact area $63/128$;
   - the open quadrilateral $W_{32} := \{(u, v) \in (2, 3) \times (1, 2) : u + v > 15/4,\; u + 64(v - 1) < 50\} \subset R_{32}$ with vertices $(2, 7/4), (11/4, 1), (3, 1), (3, 111/64)$ and exact area $59/128$;
   - the half-open triangle $T_{31} := \{(u, v) \in (2, 3] \times (0, 1] : 4u + v > 12\} \subset \overline{R_{31}}$ with vertices $(3, 0), (3, 1), (11/4, 1)$ and exact area $1/8$.

   The total area of $[0, 3]^2 \setminus (S_- \cup S_+)$ is $69/64$, which is exactly $23/192 \approx 11.98\%$ of the stretched square $[0, 3]^2$ (leaving $169/192 \approx 88.02\%$ inside $S_- \cup S_+$).

**Corollary 1.** Every finite network with $I_+ / I_- > 4$ (and in particular every putative finite global optimizer) must have at least one free vertex in $W_{13} \cup W_{32} \cup T_{31}$.

### Proof of Theorem 1

**Part 1.** Observe that $\Phi_a(H) = L_a(3) + 0 = 21 \le c_a$ for all $a$, so $H = (3, 0) \in S_-$. Similarly, $\Phi_a(D) = 0 + 4 L_a(3) = 84 \ge c_a$ for all $a$ with $\Phi_C(D) = 84 > 21$, so $D = (0, 3) \in S_+ \setminus S_-$. Define the two-valued step potential $Z : S_- \cup S_+ \to \{(1, 4), (0, 0)\}$ by
$$
Z(X) := \begin{cases} (1, 4) & \text{if } X \in S_-, \\ (0, 0) & \text{if } X \in S_+ \setminus S_-. \end{cases}
$$
We verify $(U_a(X) - U_a(Y)) \cdot (Z(X) - Z(Y)) \le 0$ for every $a \in \{A, B, C\}$ and all $X, Y \in S_- \cup S_+$. If $X, Y$ lie in the same piece, $Z(X) - Z(Y) = (0, 0)$ and the product vanishes. If $X \in S_-$ and $Y \in S_+ \setminus S_-$, then $Z(X) - Z(Y) = (1, 4)$, so
$$
(U_a(X) - U_a(Y)) \cdot (Z(X) - Z(Y)) = b_a \big(\Phi_a(X) - \Phi_a(Y)\big) \le b_a (c_a - c_a) = 0.
$$
By symmetry under swapping $X$ and $Y$, the inequality holds for all pairs in $S_- \cup S_+$. For any finite network $\mathcal{N}$ whose free vertices lie in $S_- \cup S_+$, multiplying by $g_e > 0$ on each rod $e = ij$ and summing over all $e \in E$ cancels all free-vertex injections by Kirchhoff's laws and leaves
$$
I_+ - 4 I_- = (I_+, -I_-) \cdot Z(H) + (-I_+, I_-) \cdot Z(D) = \sum_{e = ij} g_e (U_{a_e}(X_i) - U_{a_e}(X_j)) \cdot (Z(X_i) - Z(X_j)) \le 0,
$$
proving $I_+ / I_- \le 4$.

**Parts 2-4.** Because each $L_a$ is strictly increasing and affine on each band $[0, 1], [1, 2], [2, 3]$, $\Phi_a$ is strictly increasing and affine on each closed rectangle $\overline{R_{ij}}$.
- On $\overline{R_{11}}, \overline{R_{12}}, \overline{R_{21}}$, the maximum of $\Phi_a$ occurs at the upper-right corners $(1, 1), (1, 2), (2, 1)$. Direct evaluation gives $\Phi(1, 2) = (84, 84, 21) = (c_A, c_B, c_C)$, $\Phi(2, 1) = (81, 36, 9) \le (84, 84, 21)$, and $\Phi(1, 1) = (80, 20, 5) \le (84, 84, 21)$. Hence $\overline{R_{11}}, \overline{R_{12}}, \overline{R_{21}} \subset S_-$.
- On $\overline{R_{23}}, \overline{R_{33}}$, the minimum occurs at $(1, 2)$ and $(2, 2)$, where $\Phi(1, 2) = (84, 84, 21)$ and $\Phi(2, 2) = (85, 100, 25) \ge (84, 84, 21)$. Hence $\overline{R_{23}}, \overline{R_{33}} \subset S_+$.
- On $\overline{R_{22}} = [1, 2]^2$, $L_A(x) = 15 + x$, $L_B(x) = -12 + 16x$, $L_C(x) = -3 + 4x$, giving exact identities
  $$
  \Phi_A(u, v) - 84 = u + 4v - 9, \qquad \Phi_B(u, v) - 84 = 16(u + 4v - 9), \qquad \Phi_C(u, v) - 21 = 4(u + 4v - 9).
  $$
  All three differences share the exact same sign at every $(u, v) \in \overline{R_{22}}$, so $\overline{R_{22}} \subset S_- \cup S_+$.
- On $\overline{R_{13}} = [0, 1] \times [2, 3]$: $\Phi_A - 84 = 16(u + v - 3)$, $\Phi_B - 84 = 4(u + v - 3)$, and $\Phi_C - 21 = u + 64(v - 2) - 1$. Whenever $u + v \ge 3$ on $[0, 1] \times [2, 3]$, we have $v \ge 3 - u \ge 2 + (1 - u)/64$, so $\Phi_C \ge 21$ automatically and the region $u + v \ge 3$ lies in $S_+$. Likewise $u + 64(v - 2) \le 1$ lies in $S_-$. The remaining mixed set is precisely the open triangle $W_{13}$ with vertices $(0, 129/64), (0, 3), (1, 2)$ and area $\frac{1}{2}(3 - 129/64) \cdot 1 = 63/128$.
- On $\overline{R_{32}} = [2, 3] \times [1, 2]$: $\Phi_A - 84 = 4(u + v - 15/4)$, $\Phi_C - 21 = 16(u + v - 15/4)$, and $\Phi_B - 84 = u + 64(v - 1) - 50$. For $u \in (2, 3]$, $1 + (50 - u)/64 > 15/4 - u$ (equivalent to $63u > 126$), so the line $\Phi_B = 84$ lies strictly above $\Phi_A = 84$ on $(2, 3]$. Thus $\Phi_B \ge 84$ lies in $S_+$, $\Phi_A \le 84$ lies in $S_-$, and the mixed set is precisely the open quadrilateral $W_{32}$ with vertices $(2, 7/4), (11/4, 1), (3, 1), (3, 111/64)$ and exact shoelace area $59/128$.
- On $\overline{R_{31}} = [2, 3] \times [0, 1]$: $\Phi_B(u, v) \le \Phi_B(3, 1) = 37 < 84$ everywhere, so no point of $\overline{R_{31}}$ lies in $S_+$. Meanwhile $\Phi_C - 21 = 4(4u + v - 12)$ and $\Phi_A - 84 = 4u + 64v - 75$. On $\{4u + v \le 12\} \cap \overline{R_{31}}$, the maximum of $4u + 64v$ is attained at $(11/4, 1)$, where $4(11/4) + 64 = 75$, so $\Phi_A \le 84$ holds automatically there. Hence $\{4u + v \le 12\} \cap \overline{R_{31}} \subset S_-$, and the mixed set in $\overline{R_{31}}$ is precisely $T_{31} = \{(u, v) \in (2, 3] \times (0, 1] : 4u + v > 12\}$, of area $\frac{1}{2}(1/4)(1) = 1/8$.
- Summing the three areas gives $63/128 + 59/128 + 16/128 = 138/128 = 69/64$, or $(69/64)/9 = 23/192$ of $[0, 3]^2$. Checking the four knot lines against the above formulas shows that only $(11/4, 3) \times \{1\} \subset T_{31}$ lies outside $S_- \cup S_+$. $\square$

---

## 3. Theorem 2: Exact Terminal-Incidence and Tight-Rod Corridor Classification

Let $\mathcal{N}$ be a putative finite global optimizer attaining $R_* > 4$, reduced so that $V_{\text{free}} \subset (0, 3)^2$, and let $Z = (F, G)$ be a strictly interior optimal dual potential ($Z(X) \in (0, 1) \times (0, R_*)$ for all $X \in V_{\text{free}}$). For each material $a \in \{A, B, C\}$, define its **maximal corridor** and **minimal corridor**:
$$
\mathcal{R}_a^+ := \{R_{ij} : \rho_a(i, j) = \max_{c} \rho_c(i, j)\}, \qquad \mathcal{R}_a^- := \{R_{ij} : \rho_a(i, j) = \min_{c} \rho_c(i, j)\}.
$$
Explicitly, denoting $\mathcal{D} := \{R_{11}, R_{22}, R_{33}\}$:
- $\mathcal{R}_A^+ = \mathcal{D} \cup \{R_{12}, R_{13}, R_{32}\}$, $\quad \mathcal{R}_A^- = \mathcal{D} \cup \{R_{21}, R_{31}, R_{23}\}$;
- $\mathcal{R}_B^+ = \mathcal{D} \cup \{R_{13}, R_{23}, R_{21}\}$, $\quad \mathcal{R}_B^- = \mathcal{D} \cup \{R_{12}, R_{31}, R_{32}\}$;
- $\mathcal{R}_C^+ = \mathcal{D} \cup \{R_{21}, R_{31}, R_{32}\}$, $\quad \mathcal{R}_C^- = \mathcal{D} \cup \{R_{12}, R_{13}, R_{23}\}$.

**Theorem 2 (Terminal-Incidence and Corridor Rigidity).**
In any putative finite global optimizer $\mathcal{N}$ with strict interior dual $Z$:
1. (**Corridor confinement.**) Let $e = X_0 X_1$ be any rod of material $a$ with $d = U_a(X_1) - U_a(X_0) = (d_1, d_2)$ satisfying $d_1 \ne 0, d_2 \ne 0$, and let $E = Z(X_1) - Z(X_0) = (E_1, E_2)$. If $d_1 E_1 > 0$, then the open rod curve $X_t$ ($t \in (0, 1)$) can only enter open rectangles in $\mathcal{R}_a^+$. If $d_1 E_1 < 0$, $X_t$ can only enter open rectangles in $\mathcal{R}_a^-$. If $X_t$ enters both an open rectangle outside $\mathcal{R}_a^+$ and one outside $\mathcal{R}_a^-$, then $E = (0, 0)$ (so $Z(X_0) = Z(X_1)$).
2. (**Terminal-$H$ rigidity.**) Every rod incident to $H = (3, 0)$ must have material $C$. Its rod curve is confined to $\mathcal{R}_C^+$, strictly excluding $R_{12}, R_{13}, R_{23}$ (and hence no neighbor of $H$ can lie in $R_{12} \cup R_{13} \cup R_{23}$).
3. (**Terminal-$D$ rigidity.**) Every rod incident to $D = (0, 3)$ must have material $A$ or $B$ (never $C$). If material $A$, its rod curve avoids $R_{23}, R_{21}, R_{31}$; if material $B$, its rod curve avoids $R_{12}, R_{32}, R_{31}$.
4. (**No direct $H$-$D$ rod.**) No rod directly connects $H$ to $D$ in $\mathcal{N}$.

### Proof of Theorem 2

**Part 1.** Along a tight rod $e = X_0 X_1$ of material $a$, tightness gives $d_1 E_1 + d_2 E_2 = 0$, so $d_2 E_2 = -d_1 E_1$. Suppose an open segment $t \in (t_1, t_2)$ of the rod curve $X_t$ lies inside one open rectangle $R_{ij}$. Applying Tight-Rod Interpolation twice (at $t_1 < t_2$ inside $(t_1, t_2)$, preserving (D) between $X_{t_1}$ and $X_{t_2}$) in material $c \in \{A, B, C\}$ gives
$$
0 \ge (U_c(X_{t_2}) - U_c(X_{t_1})) \cdot (Z_{t_2} - Z_{t_1}) = (t_2 - t_1)^2 \frac{b_c}{b_a} \left(\frac{p_c(i)}{p_a(i)} d_1 E_1 + \frac{q_c(j)}{q_a(j)} d_2 E_2\right) = (t_2 - t_1)^2 \frac{b_c q_c(j)}{b_a p_a(i)} \big(\rho_c(i, j) - \rho_a(i, j)\big) d_1 E_1.
$$
Dividing by the positive prefactor gives $(\rho_c(i, j) - \rho_a(i, j)) d_1 E_1 \le 0$ for all $c \in \{A, B, C\}$ (cf. [1, Section 11]). Hence $d_1 E_1 > 0$ forces $\rho_a(i, j) = \max_c \rho_c(i, j)$ (i.e., $R_{ij} \in \mathcal{R}_a^+$), $d_1 E_1 < 0$ forces $R_{ij} \in \mathcal{R}_a^-$, and entering rectangles outside both forces $d_1 E_1 = 0$, hence $E_1 = E_2 = 0$.

**Parts 2-4.** For any rod $e = H X$ incident to $H = (3, 0)$ with $X = (u, v) \in (0, 3)^2$, we have $u < 3 \implies d_1 = U_{a,1}(X) - U_{a,1}(H) < 0$, $v > 0 \implies d_2 > 0$, and $F(X) < 1 = F(H) \implies E_1 < 0$. Thus $d_1 E_1 > 0$. For small $t > 0$, $X_t \in R_{31}$, where $\rho_C = 16 > 1/4 = \rho_A = \rho_B$; by Part 1, $a$ must be $C$, and $X_t$ can only enter $\mathcal{R}_C^+$, which excludes $R_{12}, R_{13}, R_{23}$. In particular, $X$ cannot lie in $R_{12} \cup R_{13} \cup R_{23}$, because an open segment of $X_t$ near $t = 1$ would then enter that open rectangle.
For any rod $e = X D$ incident to $D = (0, 3)$ with $X \in (0, 3)^2$, $d_1 = U_{a,1}(D) - U_{a,1}(X) < 0$ and $E_1 = 0 - F(X) < 0$, so $d_1 E_1 > 0$. Near $D$, $X_t \in R_{13}$, where $\rho_A = \rho_B = 4 > 1/16 = \rho_C$, so $a \in \{A, B\}$ and $X_t$ is confined to $\mathcal{R}_a^+$. Finally, a direct $H$-$D$ rod has $d_1 = -21 b_a < 0$ and $E_1 = -1 < 0$ (so $d_1 E_1 > 0$) and enters both $R_{31}$ (near $H$, requiring $a = C$) and $R_{13}$ (near $D$, requiring $a \in \{A, B\}$), a contradiction. $\square$

---

## 4. Theorem 3: Exact Adjoint-Harmonic Perturbation and Generalized Interior-Apex Forbidden Triangle

### Part A: Exact First-Order Adjoint Perturbation for Knot-Free Networks

Let $\mathcal{N} = (V, E, g, a)$ be any finite connected network whose free-vertex steady temperatures lie off the conductivity jumps, i.e., $u_i, v_i \notin \{1, 2\}$ for all $i \in V_{\text{free}}$. At each free vertex $i$ and each incident rod $e = ij$, the stretched derivatives $k^+_{e, i} := (21 K_{a_e})'(u_i) = b_{a_e} p_{a_e}(\text{band}(u_i)) > 0$ and $k^-_{e, i} := (21 K_{a_e})'(v_i) = b_{a_e} p_{a_e}(\text{band}(v_i)) > 0$ are strictly positive and locally constant.

**Theorem 3A (Adjoint-Harmonic Sensitivity).**
1. The linear harmonic systems
   $$
   \sum_{e = ij} g_e k^+_{e, i} (\phi^+_i - \phi^+_j) = 0, \qquad \sum_{e = ij} g_e k^-_{e, i} (\phi^-_i - \phi^-_j) = 0 \qquad (i \in V_{\text{free}}),
   $$
   with boundary values $\Phi(H) := (\phi^+_H, \phi^-_H) = (1, R)$ and $\Phi(D) := (\phi^+_D, \phi^-_D) = (0, 0)$ (where $R = I_+ / I_-$), admit a unique solution $\Phi(X_i) = (\phi^+_i, \phi^-_i)$, which satisfies $0 < \phi^+_i < 1$ and $0 < \phi^-_i < R$ for every $i \in V_{\text{free}}$.
2. Subdividing any rod $e = ij$ of material $a$ at $X_t$ ($U_a(X_t) = (1-t) U_a(X_i) + t U_a(X_j)$, $t \in (0, 1)$) with conductances $g_1 = g_e / t$ and $g_2 = g_e / (1 - t)$ yields $\Phi(X_t) = (1 - t) \Phi(X_i) + t \Phi(X_j)$ (independent of $k^\pm_{a, X_t}$).
3. Adding a new rod of material $b \in \{A, B, C\}$ with infinitesimal geometry factor $\epsilon > 0$ between any two points $P, Q$ on the 1-skeleton of $\mathcal{N}$ produces the exact first-order sensitivity
   $$
   \left.\frac{d}{d\epsilon}\right|_{\epsilon = 0} (I_+ - R I_-) = (U_b(P) - U_b(Q)) \cdot (\Phi(P) - \Phi(Q)).
   $$
   Consequently, any knot-free local (and hence global) optimizer must satisfy $(U_b(P) - U_b(Q)) \cdot (\Phi(P) - \Phi(Q)) \le 0$ for all $P, Q$ on its 1-skeleton and all $b \in \{A, B, C\}$, with equality on every existing rod.

### Proof of Theorem 3A

1. Writing the forward harmonic equation as $\phi^+_i = \sum_{e=ij} w^+_{ij} \phi^+_j$ with strictly positive transition probabilities $w^+_{ij} = g_e k^+_{e,i} / \sum_{e'=il} g_{e'} k^+_{e',i}$, the operator is the generator of an irreducible random walk on the connected graph $G$ absorbed at $\{H, D\}$. Existence, uniqueness, and strict interiority $0 < \phi^+_i < 1$ (and $0 < \phi^-_i < R$) follow immediately from the discrete maximum principle.
2. At a subdivided vertex $X_t$, the factor $k^+_{a, X_t} > 0$ cancels out of $(g_e / t) k^+_{a, X_t} (\phi^+_t - \phi^+_i) + (g_e / (1 - t)) k^+_{a, X_t} (\phi^+_t - \phi^+_j) = 0$, giving $\phi^+_t = (1 - t)\phi^+_i + t \phi^+_j$, and identically for $\phi^-_t$.
3. Differentiating the forward Kirchhoff balance at every vertex $i \in V$ with respect to $\epsilon$ at $\epsilon = 0$ (after subdividing if $P$ or $Q$ is an interior rod point):
   - at $H$: $\delta I_+ = \sum_{e=Hj} g_e (-k^+_{e, j} \delta u_j) + \delta I_+^{\text{new}}$;
   - at $i \in V_{\text{free}}$: $0 = \sum_{e=ij} g_e (k^+_{e, i} \delta u_i - k^+_{e, j} \delta u_j) + \delta I_i^{\text{new}}$,
   where $\delta I_P^{\text{new}} = U_{b,1}(P) - U_{b,1}(Q)$, $\delta I_Q^{\text{new}} = -\delta I_P^{\text{new}}$, and $\delta I_i^{\text{new}} = 0$ otherwise. Multiplying the equation at vertex $i$ by $\phi^+_i$ (with $\phi^+_H = 1, \phi^+_D = 0$) and summing over all $i \in V$, the coefficient of $\delta u_i$ for each $i \in V_{\text{free}}$ is $\sum_{e=ij} g_e k^+_{e,i} (\phi^+_i - \phi^+_j) = 0$. Hence $\delta I_+ = \sum_i \phi^+_i \delta I_i^{\text{new}} = (U_{b,1}(P) - U_{b,1}(Q))(\phi^+_P - \phi^+_Q)$. For the reverse experiment, $I_- = -B_H^-$, so the identical calculation with $\phi^-_H = R, \phi^-_D = 0$ yields $-R \,\delta I_- = (U_{b,2}(P) - U_{b,2}(Q))(\phi^-_P - \phi^-_Q)$. Adding the two identities gives $\delta(I_+ - R I_-) = (U_b(P) - U_b(Q)) \cdot (\Phi(P) - \Phi(Q))$. $\square$

### Part B: Generalized Interior-Apex Forbidden Triangle

**Theorem 3B (Generalized Forbidden Triangle for Arbitrary Apex $W$).**
Let $\mathcal{N}$ be a putative finite global optimizer with optimal dual $Z$. Let $X_0, X_1 \in V_{\text{free}}$ be linked by a rod of material $a$, and let both $X_0$ and $X_1$ be linked to **any** vertex $W \in V$ (terminal or interior) by rods of material $b$. Set $d_c := U_c(X_1) - U_c(X_0)$ and $v_i := U_b(X_i) - U_b(W)$ ($i = 0, 1$). Suppose:
1. $U_b$ is affine along the material-$a$ rod curve between $X_0$ and $X_1$ in fractional length $t \in [0, 1]$;
2. $d_a, d_b$ are linearly independent;
3. $v_0, v_1$ are linearly independent.

Then **every** optimal dual $Z$ satisfies $Z(X_0) = Z(X_1) = Z(W)$. In particular:
- If $W \in \{H, D\}$, this contradicts strict interiority [1, Section 8], ruling out global optimality (recovering [1, Section 10]).
- If $W \in V_{\text{free}}$ and $\mathcal{N}$ is knot-free, then no connected subgraph of forced-equal vertices can consist solely of vertices whose neighbors all lie in the subgraph (by the harmonic maximum principle of Theorem 3A).

### Proof of Theorem 3B

Write $\Delta Z_i := Z(X_i) - Z(W)$ ($i = 0, 1$). By tightness of $X_0 W$ and $X_1 W$ in material $b$, $v_0 \cdot \Delta Z_0 = 0$ and $v_1 \cdot \Delta Z_1 = 0$. At the midpoint $X_{1/2}$ of the $a$-rod $X_0 X_1$, Hypothesis 1 gives $U_b(X_{1/2}) - U_b(W) = \frac{1}{2}(v_0 + v_1)$, and Tight-Rod Interpolation gives $Z_{1/2} - Z(W) = \frac{1}{2}(\Delta Z_0 + \Delta Z_1)$. Testing $X_{1/2}$ against $W$ in material $b$ yields
$$
0 \ge \frac{v_0 + v_1}{2} \cdot \frac{\Delta Z_0 + \Delta Z_1}{2} = \frac{1}{4}(v_0 \cdot \Delta Z_1 + v_1 \cdot \Delta Z_0) = -\frac{1}{4}(v_1 - v_0) \cdot (\Delta Z_1 - \Delta Z_0) = -\frac{1}{4} d_b \cdot (Z(X_1) - Z(X_0)) \ge 0,
$$
where the final inequality is (D) applied to $(X_0, X_1)$ in material $b$. Hence $d_b \cdot (Z(X_1) - Z(X_0)) = 0$. Together with tightness $d_a \cdot (Z(X_1) - Z(X_0)) = 0$ and linear independence of $d_a, d_b$, this forces $Z(X_1) = Z(X_0)$, i.e. $\Delta Z_1 = \Delta Z_0$. Then $v_0 \cdot \Delta Z_0 = v_1 \cdot \Delta Z_0 = 0$; by linear independence of $v_0, v_1$, $\Delta Z_0 = 0$, so $Z(X_0) = Z(X_1) = Z(W)$. $\square$

---

## 5. Theorem 4: Differentiable-Vertex Decoupling and Universal Factor-8 Rigidity

We now prove the main structural obstruction of this submission for arbitrary finite topologies; it is conditional on differentiability of the dual at the vertex considered.

**Theorem 4 (Differentiable-Vertex Decoupling and Universal Factor-8 Law).**
Let $\mathcal{N}$ be a putative finite global optimizer attaining $R_*$, and let $X \in V_{\text{free}} \cap R_{ij}$ be any free vertex lying in an open off-diagonal rectangle $R_{ij}$ ($i \ne j$). Suppose an optimal global dual potential $Z = (F, G)$ is differentiable at $X$, with Jacobian $DZ(X) = \begin{pmatrix} F_u & F_v \\ G_u & G_v \end{pmatrix}$.

1. (**Critical-point rigidity.**) If $DZ(X) = 0$, then every neighbor $Y$ of $X$ in $\mathcal{N}$ satisfies $Z(Y) = Z(X)$. In particular, if $Z$ is strictly interior, $X$ cannot be adjacent to $H$ or $D$.
2. (**Nonzero-Jacobian decoupling and factor-8 law.**) If $DZ(X) \ne 0$, then for every material $a \in \{A, B, C\}$, the symmetric matrix
   $$
   M_a(X) := \begin{pmatrix} 2 \rho_a F_u & \rho_a F_v + G_u \\ \rho_a F_v + G_u & 2 G_v \end{pmatrix}
   $$
   is nonzero and negative semidefinite ($M_a(X) \preceq 0$, $M_a(X) \ne 0$), so $\dim \ker(M_a(X)) \le 1$. Moreover:
   - (a) Every rod $e = XY$ of material $a$ incident to $X$ (even if $Y \notin R_{ij}$) has its initial tangent vector $\xi_e = (\dot u_e, \dot v_e)$ in $\ker(M_a(X))$ and satisfies $Z(Y) - Z(X) = DZ(X) \xi_e$.
   - (b) All $\rho_{\min}$-rods incident to $X$ share a single forward-to-reverse current ratio $r_{\min}(X)$ (in $\mathbb{R} \cup \{\infty\}$), and all $\rho_{\max}$-rods incident to $X$ share a single forward-to-reverse current ratio $r_{\max}(X)$.
   - (c) Whenever $X$ has at least one $\rho_{\min}$-rod and at least one $\rho_{\max}$-rod with nonzero currents and $F_u < 0, G_v < 0$, we have $F_v \ne 0, G_u \ne 0$, and the two current ratios satisfy the **universal factor-8 law**
     $$
     \left|\frac{r_{\max}(X)}{r_{\min}(X)}\right| = \sqrt{\frac{\rho_{\max}}{\rho_{\min}}} = 8;
     $$
     in particular, $r_{\max}(X) \ne r_{\min}(X)$.
   - (d) (**Zero net mixing.**) Let $(J^+_{\min}, J^-_{\min})$ and $(J^+_{\max}, J^-_{\max})$ denote the total outward forward and reverse currents at $X$ along all $\rho_{\min}$-rods and all $\rho_{\max}$-rods, respectively. If $F_u < 0$ and $G_v < 0$, Kirchhoff's balances force $J^+_{\min} = J^-_{\min} = J^+_{\max} = J^-_{\max} = 0$, so $X$ decouples into two non-interacting sub-vertices (pure-$\rho_{\min}$ and pure-$\rho_{\max}$) with identical steady-state temperatures and terminal currents $I_+, I_-$. In the degenerate cases, $F_u = 0, G_v < 0$ forces $I^-_e = 0$ on every rod at $X$ (hence $J^-_{\min} = J^-_{\max} = 0$), and $G_v = 0, F_u < 0$ forces $I^+_e = 0$ on every rod at $X$ (hence $J^+_{\min} = J^+_{\max} = 0$).

**Corollary 2 (Singularity Necessity for Interior Mixing).**
In any putative finite global optimizer $\mathcal{N}$, every free vertex $X \in V_{\text{free}} \cap R_{ij}$ ($i \ne j$) at which nonzero net forward and reverse currents transfer between $\rho_{\min}$-rods and $\rho_{\max}$-rods ($J^+_{\min} \ne 0$ and $J^-_{\min} \ne 0$) must be either a **point of non-differentiability** or a **critical point ($DZ(X) = 0$)** of **every** optimal global dual potential $Z$.

### Proof of Theorem 4

Since $X \in R_{ij}$ is interior to the open rectangle $R_{ij}$, for any $w \in \mathbb{R}^2$ and sufficiently small $t > 0$, $X + t w \in R_{ij}$ and $U_a(X + t w) - U_a(X) = t D_a w$ where $D_a = \operatorname{diag}(b_a p_a, b_a q_a) \succ 0$. Applying (D) to $(X + t w, X)$, dividing by $t^2$, and letting $t \to 0^+$ using differentiability of $Z$ at $X$ gives
$$
w^T D_a DZ(X) w \le 0 \qquad \forall w \in \mathbb{R}^2,
$$
which, upon dividing by $b_a q_a > 0$ and symmetrizing, is precisely $M_a(X) \preceq 0$ for all $a \in \{A, B, C\}$.

**Step 1 (Gradient forcing along tight rods).** Let $e = XY$ be any rod of material $a$ incident to $X$. For small $t > 0$, the interpolated point $P(t) = X_t$ lies in $R_{ij}$, where $U_a(P(t)) = U_a(X) + t (U_a(Y) - U_a(X))$ is affine in $t$, so $P(t) = X + t \xi_e$ with $\xi_e = D_a^{-1}(U_a(Y) - U_a(X))$ and $Z_t = Z(X) + t \zeta_e$ with $\zeta_e = Z(Y) - Z(X)$. By Tight-Rod Interpolation, $Z_t$ satisfies (D) against $W = X + t w$ for every $w \in \mathbb{R}^2$ and small $t > 0$. Expanding $(U_a(P(t)) - U_a(W)) \cdot (Z_t - Z(W)) \le 0$, dividing by $t^2$, and letting $t \to 0^+$ yields
$$
f(w) := (\xi_e - w)^T D_a (\zeta_e - DZ(X) w) \le 0 \qquad \forall w \in \mathbb{R}^2.
$$
Since $f(\xi_e) = 0$, $w = \xi_e$ is a global maximum of the smooth function $f$ on $\mathbb{R}^2$. Evaluating the first-order condition $\nabla f(\xi_e) = 0$ gives $-D_a (\zeta_e - DZ(X) \xi_e) = 0$. Since $D_a \succ 0$, this forces
$$
\zeta_e = DZ(X) \xi_e.
$$
If $DZ(X) = 0$, this immediately yields $Z(Y) - Z(X) = \zeta_e = 0$ for every neighbor $Y$ of $X$, proving Part 1.

**Step 2 (Rank-1 kernel rigidity).** Assume $DZ(X) \ne 0$. If $M_a(X) = 0$ for some $a$, then $F_u = 0$, $G_v = 0$, and $\rho_a F_v + G_u = 0$. For any material $c$ with $\rho_c \ne \rho_a$ (which exists because $i \ne j$), $M_c(X) \preceq 0$ with $F_u = G_v = 0$ forces $\det(M_c(X)) = -(\rho_c F_v + G_u)^2 \ge 0$, hence $\rho_c F_v + G_u = 0$. Since $\rho_a \ne \rho_c$, this forces $F_v = G_u = 0$, contradicting $DZ(X) \ne 0$. Thus $M_a(X) \preceq 0$ and $M_a(X) \ne 0$ for all $a \in \{A, B, C\}$, so $\dim \ker(M_a(X)) \le 1$.

By Step 1 and tightness of $e$, $0 = \xi_e^T D_a \zeta_e = \xi_e^T D_a DZ(X) \xi_e = \frac{1}{2} b_a q_a \,\xi_e^T M_a(X) \xi_e$. Since $M_a(X) \preceq 0$, this holds if and only if $\xi_e \in \ker(M_a(X))$, proving (a).

**Step 3 (Exact current ratios, factor-8 law, and decoupling).** Along any rod $e = XY$ of material $a$, the outward forward and reverse currents at $X$ are $I^+_e = g_e (U_{a,1}(X) - U_{a,1}(Y)) = -g_e b_a p_a \dot u_e$ and $I^-_e = g_e (U_{a,2}(X) - U_{a,2}(Y)) = -g_e b_a q_a \dot v_e$, regardless of whether $Y$ lies inside $R_{ij}$ or crosses into other rectangles. Therefore $I^+_e / I^-_e = \rho_a (\dot u_e / \dot v_e)$. Since $\dim \ker(M_a(X)) \le 1$ and $M_a(X)$ depends on $a$ only through $\rho_a$, all $\rho_{\min}$-rods share one ratio $r_{\min}(X)$ and all $\rho_{\max}$-rods share one ratio $r_{\max}(X)$, proving (b).

Now suppose $X$ has both a $\rho_{\min}$-rod and a $\rho_{\max}$-rod with nonzero currents. Then $\det(M_{\rho_{\min}}) = \det(M_{\rho_{\max}}) = 0$, i.e., $4 \rho F_u G_v = (\rho F_v + G_u)^2$ for $\rho \in \{\rho_{\min}, \rho_{\max}\}$.
- If $F_u = 0$ and $G_v < 0$, then $\rho F_v + G_u = 0$ for both $\rho$, so $F_v = G_u = 0$ and $\ker(M_a) = \operatorname{span}\{(1, 0)\}$, forcing $\dot v_e = 0$ and hence $I^-_e = 0$ on every rod at $X$ ($J^-_{\min} = J^-_{\max} = 0$).
- If $G_v = 0$ and $F_u < 0$, then similarly $F_v = G_u = 0$ and $\ker(M_a) = \operatorname{span}\{(0, 1)\}$, forcing $\dot u_e = 0$ and hence $I^+_e = 0$ on every rod at $X$ ($J^+_{\min} = J^+_{\max} = 0$).
- If $F_u < 0$ and $G_v < 0$, then $4 \rho F_u G_v > 0$, so $F_v \ne 0$ and $G_u \ne 0$ (otherwise $4 \rho F_u G_v$ could not equal a constant or $c \rho^2$ at two distinct values of $\rho$). Expanding $\rho^2 F_v^2 + 2\rho(F_v G_u - 2 F_u G_v) + G_u^2 = 0$ with roots $\rho_{\min}, \rho_{\max}$, Vieta's product gives $G_u^2 / F_v^2 = \rho_{\min} \rho_{\max}$, so $G_u = \pm \sqrt{\rho_{\min} \rho_{\max}} F_v$. From $2 \rho F_u \dot u + (\rho F_v + G_u) \dot v = 0$,
  $$
  r(\rho) = \rho \frac{\dot u}{\dot v} = -\frac{\rho F_v + G_u}{2 F_u} = -\frac{F_v}{2 F_u} \left(\rho \pm \sqrt{\rho_{\min} \rho_{\max}}\right).
  $$
  Taking the ratio at $\rho_{\max}$ and $\rho_{\min}$ yields
  $$
  \left|\frac{r_{\max}(X)}{r_{\min}(X)}\right| = \left|\frac{\rho_{\max} \pm \sqrt{\rho_{\min} \rho_{\max}}}{\rho_{\min} \pm \sqrt{\rho_{\min} \rho_{\max}}}\right| = \sqrt{\frac{\rho_{\max}}{\rho_{\min}}} = \sqrt{64} = 8.
  $$
  In particular $r_{\max}(X) \ne r_{\min}(X)$. Kirchhoff's balances at $X$ read $J^-_{\min} + J^-_{\max} = 0$ and $r_{\min}(X) J^-_{\min} + r_{\max}(X) J^-_{\max} = 0$, whose nonzero determinant $r_{\max}(X) - r_{\min}(X) \ne 0$ forces $J^-_{\min} = J^-_{\max} = 0$ and hence $J^+_{\min} = J^+_{\max} = 0$. $\square$

---

## 6. A 6-Rod Rational Bridge as an Illustration of Theorem 1 (earlier work credited)

**Credit.** Six-rod bridges beating the series-parallel bound $4$ are not new. The note *When a bridge beats every stack* by Zhang and Cui [3, Section 5] already gives a six-rod rational bridge with the **same connections and the same materials** as the example below ($HP$: $C$, $PD$: $B$, $PQ$: $C$, $HJ$: $C$, $JQ$: $A$, $QD$: $A$), with free vertices $P = (21/17, 2)$, $J = (749/284, 1)$, $Q = (8/11, 23/11)$ and the **larger** ratio
$$
\frac{I_+}{I_-} = \frac{12019756}{2676103} \approx 4.4915147 .
$$
Our example below has the smaller ratio $2150912/479025 \approx 4.4901874$; the exact difference is $12019756/2676103 - 2150912/479025 = 1701561964/1281920239575 > 0$. Our example is moreover just the instance $M = N = 1$ (one branch, one branch vertex, $a_0 = 18/25$, $b_0 = 1/10$, $x_0 = 47/200$, $y_0 = 0$) of the branch family and weight-reconstruction formulas of [1, Sections 12-14]. It is therefore **not** listed as a result of this submission; it is kept only as an illustration of Theorem 1.

**Small sizes (known).** Combining the series-parallel bound $R_{\text{SP}} = 4$ [3, Section 4] with the graph-theoretic fact that every connected two-terminal graph with at most $4$ edges is series-parallel gives $R_1 = 1$ and $R_2 = R_3 = R_4 = 4$ (attained by the 2-rod network $H \xrightarrow{C} (1, 2) \xrightarrow{A} D$). Since the six-rod bridge of [3, Section 5] exceeds $4$, $R_6 \ge 12019756/2676103$ [3].

**Illustration of Theorem 1 (Corollary 1).** Every network with $I_+/I_- > 4$ must have a free vertex in $W_{13} \cup W_{32} \cup T_{31}$. In both six-rod bridges this vertex is $Q$:
- in the bridge of [3, Section 5], $Q = (8/11, 23/11)$ satisfies $u + v = 31/11 < 3$ and $u + 64(v - 2) = 72/11 > 1$, so $Q \in W_{13}$, while $P \in S_+$ and $J \in S_-$;
- in our instance of [1, Sections 12-14], the free vertices are $J = (581/220, 1)$, $Q = (18/25, 21/10) \in W_{13}$, $P = (247/200, 2)$; rods $HJ$ ($C$), $JQ$ ($A$), $QD$ ($A$), $HP$ ($C$), $PQ$ ($C$), $PD$ ($B$), with geometry factors reconstructed from reverse magnitudes $1, 1, 1+E, E/\phi, E, E(1/\phi - 1)$ where $\phi = 2632/4665$ and $E = 448/429$; its exact ratio is $I_+/I_- = 2150912/479025$.

Both networks are checked in exact rational arithmetic (positive geometry factors, zero forward and reverse imbalance at $J, Q, P$, the exact ratios above, and $Q \in W_{13}$): certificates POS-14 and POS-23 in verify_certificate.py.

---

## 7. Remark 5: Necessary Conditions for a Finite Optimizer (not a characterization)

*Revision 2.* The first version stated here a "Theorem 5 (Exact Conditional Reduction)" as an if-and-only-if. That statement had no proof of the converse direction, used the same symbol $\mathcal{N}$ for the given network and for the network asserted to exist, and did not say for which dual potential the rods are tight. It was also not tested by any check in the verifier. **Theorem 5 is withdrawn.** What remains is the following list of necessary conditions, each of which is proved above or in [1]. We make no claim that they are sufficient.

Fix $s = R_*$ and let $\mathcal{Z}$ denote the set of all functions $Z = (F, G)$ satisfying the conditions of Section 1 (box constraints, terminal values $Z(H) = (1, R_*)$, $Z(D) = (0, 0)$ and (D)); $\mathcal{Z}$ is non-empty by [1, Sections 6-7].

**Remark 5.** Suppose a finite network $\mathcal{N}$ attains $R_*$, and reduce it as in [1, Section 8] so that $V_{\text{free}}(\mathcal{N}) \subset (0, 3)^2$. Then:
0. (**Tight-rod criterion, Zhang and Cui [1, Section 6].**) Every rod of $\mathcal{N}$ is tight for **every** $Z \in \mathcal{Z}$, and [1, Section 8] provides some $Z^\circ \in \mathcal{Z}$ that is strictly inside the box at every free vertex of $\mathcal{N}$.
1. $V_{\text{free}}(\mathcal{N}) \cap (W_{13} \cup W_{32} \cup T_{31}) \ne \emptyset$ (Corollary 1, since $R_* > 4.5057 > 4$ [1, Section 15]).
2. With $Z = Z^\circ$: every rod incident to $H$ has material $C$ and every rod incident to $D$ has material $A$ or $B$, with the corridor restrictions of Theorem 2(2)-(3); there is no direct $H$-$D$ rod; and every rod with $d_1 d_2 \ne 0$ obeys the corridor confinement of Theorem 2(1).
3. For **every** $Z \in \mathcal{Z}$, no triangle of $\mathcal{N}$ satisfies the hypotheses of Theorem 3B with apex $W \in \{H, D\}$, and every triangle satisfying them with a free apex $W$ has $Z(X_0) = Z(X_1) = Z(W)$. If $\mathcal{N}$ is knot-free, its own harmonic adjoint $\Phi$ (Theorem 3A; this is a network-dependent function, not an element of $\mathcal{Z}$) satisfies $(U_b(P) - U_b(Q)) \cdot (\Phi(P) - \Phi(Q)) \le 0$ for all $P, Q$ on the 1-skeleton of $\mathcal{N}$ and all materials $b$.
4. For **every** $Z \in \mathcal{Z}$, every free vertex $X \in V_{\text{free}}(\mathcal{N}) \cap R_{ij}$ ($i \ne j$) with $J^+_{\min} \ne 0$ and $J^-_{\min} \ne 0$ lies in $\Sigma(Z) := \{X \in R_{ij} : Z \text{ is not differentiable at } X \text{ or } DZ(X) = 0\}$ (Theorem 4 and Corollary 2).

Conditions 1-4 are consequences of Theorems 1-4 together with condition 0; they narrow where the vertices of a finite optimizer can sit, but we do not know whether a network satisfying 0-4 must attain $R_*$, and we do not claim this. Whether some $Z \in \mathcal{Z}$ can support a finite tight-rod network whose mixing vertices sit on non-differentiable kinks, critical points ($DZ = 0$) or the knot grid $\mathcal{K}$ remains open.

---


## References

1. X. Zhang and Z. Cui, *Can a finite rectifier be optimal?* (PC-91199 accompanying note), GitHub repository DelicateNorman/fourier-network-limit at commit 32abbcb7bf6d7e14226aeba3c4c6fc2b6d914d7b, Dec. 27, 2026; Physics Commons Issue #10747.
2. C. Lv (Lyu), *Geometry-independent limits of passive thermal rectification: optimal bilayers and gains from material diversity*, Research Square, doi:10.21203/rs.3.rs-11058050/v1, Sept. 17, 2026, Appendix C, (41)-(45).
3. X. Zhang and Z. Cui, *When a bridge beats every stack*, GitHub repository DelicateNorman/thermal-bridge at commit e1b7d4fe5f91776499b8e0c31163b756741df710, and Physics Commons Issue #8500 (including review comment #8093701529 and quadratic certificate follow-up #8123146450).
4. Physics Commons Issue #9163 (high-contrast asymptotic problem and review).
