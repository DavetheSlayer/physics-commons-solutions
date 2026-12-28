# Exact Rational General-POVM and Projective Upper Bounds for the 3-to-1 Qutrit QRAC (PC-91240)

## 1. Problem Formulation and Summary of Results

Consider the 3-to-1 qutrit quantum random access code (QRAC) on $\mathbb{C}^3$. Alice receives a uniform string $x = (x_1, x_2, x_3) \in \{0, 1, 2\}^3$ and sends a qutrit state $\rho_x$ ($\rho_x \succeq 0$, $\mathrm{Tr}(\rho_x) = 1$). Bob receives an independent uniform index $y \in \{1, 2, 3\}$ and applies a 3-outcome POVM $\{M_{b|y}\}_{b=0}^2$ on $\mathbb{C}^3$ ($M_{b|y} \succeq 0$, $\sum_{b=0}^2 M_{b|y} = I_3$). Optimizing over Alice's states $\rho_x$ for fixed measurements yields the average success probability
$$p = \frac{1}{81} \sum_{x \in \{0,1,2\}^3} \lambda_{\max}(S_x), \qquad S_x := M_{x_1|1} + M_{x_2|2} + M_{x_3|3}.$$
The mutually unbiased bases (MUB) benchmark is $p_{\mathrm{MUB}} = \frac{4 + 2r}{9} \approx 0.69714623169$, where $r > 1$ is the unique real root of $3r^3 - 3r - 1 = 0$.

In Farkas, Miklin, and Tavakoli (*Quantum* **9**, 1643, 2025, arXiv:2312.14142), the best analytic upper bound for general POVMs is Corollary 1, $p \le \frac{1 + 2/\sqrt{3}}{3} \approx 0.71823376$, while the tightest numerical SDP upper bound in Table 1 is $p \le 0.69853$ under the assumption that all three measurements are projective.

We prove and certify in exact pure-rational arithmetic (zero floats, zero sampling, standalone Python standard-library verifier `verify_certificate.py`) five theorems advancing PC-91240:

1. **Theorem 1 (Unconditional General-POVM Upper Bound):** For *all* triples of 3-outcome POVMs on $\mathbb{C}^3$ (with zero projectivity assumption),
   $$p \le \frac{629160673}{900000000} \approx 0.699067414444.$$
   This closes **90.9%** of the gap between FMT Corollary 1 ($0.71823376$) and $p_{\mathrm{MUB}}$ ($0.69714623$).
2. **Theorem 2 (Exact Zero-Sum Identity, $\mathfrak{su}(3)$ Cartan Identity, and Zero-Sampling Level-4 Bound on $F$):** For *all* triples of rank-1 projective measurements (orthonormal bases) $\{P_a\}, \{Q_b\}, \{R_c\}$ on $\mathbb{C}^3$, setting $q_x := \mathrm{Tr}(S_x^2)$ and $d_x := \det(S_x)$,
   $$\sum_{x \in \{0,1,2\}^3} \Big(6(q_x - 5)d_x + (q_x - 5)^2\Big) = 0,$$
   and the quartic cyclic-triple-product invariant
   $$F(P, Q, R) := \sum_{a,b,c=0}^2 \Big(d_{abc} + \frac{1}{2}(q_{abc} - 5)\Big)^2 = \sum_{a,b,c=0}^2 \big(2\operatorname{Re}\mathrm{Tr}(P_a Q_b R_c)\big)^2$$
   satisfies the exact zero-sampling Level-4 ($N = 511$) lower bound
   $$F(P, Q, R) \ge \frac{769}{500} = 1.538.$$
3. **Theorem 3 (Exact Rational Projective Upper Bound Breaking FMT Table 1):** For *all* triples of rank-1 projective measurements on $\mathbb{C}^3$,
   $$p \le \frac{56577444049273}{81000000000000} \approx 0.698486963571.$$
   This is an exact rational upper bound strictly below both the uniform-triple-product (UTP) ceiling $L_0/3 \approx 0.69888279$ and FMT Table 1's best numerical projective SDP bound ($0.69853$).
4. **Theorem 4 (Extremal POVM Classification & Elimination of Non-$(1,1,1)$ Projective Types):** Every extremal 3-outcome POVM on $\mathbb{C}^3$ has rank tuple $(1,1,1)$, $(2,1,0)$, $(3,0,0)$, or $(2,1,1)$ (a rank-1 projector plus a rank-1 qubit POVM on its orthogonal complement). Any triple containing a projective POVM of type $(2,1,0)$ satisfies $p \le \frac{156002191}{225000000} \approx 0.6933430711 < p_{\mathrm{MUB}}$ (directly from the Theorem 1 defect), and any triple containing a trivial POVM of type $(3,0,0)$ satisfies $p \le \frac{4 + \sqrt{3}}{9} < \frac{287}{450} \approx 0.6377777778 < p_{\mathrm{MUB}}$.
5. **Theorem 5 (Exact Algebraic MUB Benchmark over $\mathbb{Q}(\omega)$):** The three Weyl-Heisenberg MUBs achieve $p_{\mathrm{MUB}} = \frac{4+2r}{9} \in [0.697146231688, 0.697146231711]$ and $F(P, Q, R) = 2$, certified in exact arithmetic over $\mathbb{Q}(\omega)$ with $\omega^2 + \omega + 1 = 0$.

---

## 2. Proof of Theorem 1 (General-POVM Spectral-Sum Identities and Degree-3 SOS)

### 2.1. Exact Degree-$\le 3$ Global Spectral-Sum Identities

Let $\{M_{a|1}\}, \{M_{b|2}\}, \{M_{c|3}\}$ be three arbitrary 3-outcome POVMs on $\mathbb{C}^3$ ($M_{a|y} \succeq 0$, $\sum_{a=0}^2 M_{a|y} = I_3$), and $S_{abc} = M_{a|1} + M_{b|2} + M_{c|3}$. For any $3 \times 3$ Hermitian matrix $A$, write $e_1(A) = \mathrm{Tr}(A)$, $e_2(A) = \frac{1}{2}(e_1(A)^2 - \mathrm{Tr}(A^2))$, $e_3(A) = \det(A)$, and $p_k(A) = \mathrm{Tr}(A^k)$.

**Lemma 1.** *For any three 3-outcome POVMs on $\mathbb{C}^3$, the following seven global identities hold identically:*
1. $\sum_x 1 = 27$.
2. $\sum_x e_1(S_x) = 81$.
3. $\sum_x e_1(S_x)^2 = 162 + 9 \sum_{y,a} e_1(M_{a|y})^2$.
4. $\sum_x e_2(S_x) = 54 + 9 \sum_{y,a} e_2(M_{a|y})$.
5. $\sum_x e_1(S_x)^3 = 162 + 54 \sum_{y,a} e_1(M_{a|y})^2 + 9 \sum_{y,a} e_1(M_{a|y})^3$.
6. $\sum_x \mathrm{Tr}(S_x^3) = 18 + 18 \sum_{y,a} \mathrm{Tr}(M_{a|y}^2) + 9 \sum_{y,a} \mathrm{Tr}(M_{a|y}^3)$.
7. $\sum_x e_3(S_x) = 6 + 6 \sum_{y,a} e_2(M_{a|y}) + 9 \sum_{y,a} e_3(M_{a|y})$.

*Proof.* Write $A_a = M_{a|1}$, $B_b = M_{b|2}$, $C_c = M_{c|3}$, with $\sum_a A_a = \sum_b B_b = \sum_c C_c = I_3$ and $t_{a|y} = \mathrm{Tr}(M_{a|y})$ ($\sum_a t_{a|y} = 3$). Summing independently over $(a, b, c) \in \{0, 1, 2\}^3$:
- **(1)-(2):** $\sum_{a,b,c} \mathrm{Tr}(A_a + B_b + C_c) = 3 \cdot 9 \cdot \mathrm{Tr}(I_3) = 81$.
- **(3):** Expanding $(t_a + t_b + t_c)^2$, the squared terms give $9\sum_{y,a} e_1(M_{a|y})^2$ and the three cross terms each give $2 \cdot 3 \cdot 3 \cdot 3 = 54$, yielding $162 + 9\sum_{y,a} e_1(M_{a|y})^2$.
- **(4):** Similarly, $\sum_x \mathrm{Tr}(S_x^2) = 9\sum_{y,a}\mathrm{Tr}(M_{a|y}^2) + 3 \cdot 2 \cdot 3 \cdot \mathrm{Tr}(I_3^2) = 54 + 9\sum_{y,a}\mathrm{Tr}(M_{a|y}^2)$. Substituting into $e_2(S) = \frac{1}{2}(e_1(S)^2 - \mathrm{Tr}(S^2))$ yields $54 + 9\sum_{y,a} e_2(M_{a|y})$.
- **(5):** Expanding $(t_a + t_b + t_c)^3$, the cubes give $9\sum_{y,a} e_1(M_{a|y})^3$, the six ordered pairs $(y, y')$ each give $3 \cdot 3 \cdot 3 \sum_a t_{a|y}^2 = 27\sum_a t_{a|y}^2$ (total $54\sum_{y,a} e_1(M_{a|y})^2$), and the triple cross term gives $6 \cdot 3^3 = 162$.
- **(6):** Expanding $\mathrm{Tr}((A_a + B_b + C_c)^3)$, the cubes give $9\sum_{y,a}\mathrm{Tr}(M_{a|y}^3)$, the six ordered pairs $(y, y')$ each give $3 \cdot 3 \sum_a \mathrm{Tr}(M_{a|y}^2 I_3) = 9\sum_a \mathrm{Tr}(M_{a|y}^2)$ (total $18\sum_{y,a}\mathrm{Tr}(M_{a|y}^2)$), and the two cyclic triple products give $3\mathrm{Tr}(I_3^3) + 3\mathrm{Tr}(I_3^3) = 18$.
- **(7):** Expanding $\sum_x e_1(S_x)\mathrm{Tr}(S_x^2)$ gives $9\sum_{y,a} e_1(M_{a|y})\mathrm{Tr}(M_{a|y}^2) + 18\sum_{y,a}\mathrm{Tr}(M_{a|y}^2) + 12\sum_{y,a} e_1(M_{a|y})^2 + 54$. Substituting (5), (6), and this sum into Newton's identity $6 e_3(S) = e_1(S)^3 - 3 e_1(S)\mathrm{Tr}(S^2) + 2\mathrm{Tr}(S^3)$ gives
  $$6\sum_x e_3(S_x) = 36 + 18\sum_{y,a}(e_1(M_{a|y})^2 - \mathrm{Tr}(M_{a|y}^2)) + 9\sum_{y,a}(e_1^3 - 3 e_1 p_2 + 2 p_3)(M_{a|y}) = 36 + 36\sum_{y,a} e_2(M_{a|y}) + 54\sum_{y,a} e_3(M_{a|y}).$$
  Dividing by 6 yields (7). $\square$

### 2.2. Exact Rational Degree-3 Homogeneous Simplex SOS Certificate

For $c = (c_0, \dots, c_6) \in \mathbb{Q}^7$ and $\mu \in \mathbb{Q}$, define the degree-3 spectral polynomial on $S_x$:
$$P_S(S) := c_0 + c_1 e_1(S) + c_2 e_1(S)^2 + c_3 e_2(S) + c_4 e_1(S)^3 + c_5 \mathrm{Tr}(S^3) + c_6 e_3(S),$$
and the single-effect defect relative to rank-1 projectors ($m = (1, 0, 0)$):
$$D_c(M) := 9 c_2(e_1^2 - 1) + 9 c_3 e_2 + c_4(54(e_1^2 - 1) + 9(e_1^3 - 1)) + c_5(18(p_2 - 1) + 9(p_3 - 1)) + c_6(6 e_2 + 9 e_3).$$
By Lemma 1 and $\sum_{a=0}^2 (e_1(M_{a|y}) - 1) = 0$,
$$\sum_{x} P_S(S_x) = \sum_{k=0}^6 c_k \Sigma_k^{(1)} + \sum_{y=1}^3 \sum_{a=0}^2 \Big(D_c(M_{a|y}) + \mu (e_1(M_{a|y}) - 1)\Big),$$
where $\Sigma^{(1)} = (27, 81, 243, 54, 729, 261, 6)$ are the rank-1 projective global sums. Parameterize the ordered eigenvalue simplex $0 \le \lambda_3 \le \lambda_2 \le \lambda_1 \le R$ by $x = (u, v, w, z) \in \mathbb{R}_{\ge 0}^4$ with $u + v + w + z = R$ via $\lambda_3 = u$, $\lambda_2 = u + v$, $\lambda_1 = u + v + w$, $z = R - \lambda_1$ ($R = 3$ for $S_x$, $R = 1$ for $M_{a|y}$). Homogenizing to degree 3 via $(u+v+w+z)/R = 1$, a weighted SOS decomposition
$$H(x) = \sum_{t=0}^3 x_t \, (x^T Q_t x) + \sum_{|\alpha|=3} r_\alpha x^\alpha, \qquad Q_t \succeq 0, \quad r_\alpha \ge 0,$$
certifies nonnegativity on the entire simplex. In `verify_certificate.py`, we certify all eight $4 \times 4$ rational PSD matrices $Q^{(S)}_t, Q^{(M)}_t$ via exact rational $LDL^T$, all 40 nonnegative remainders, and both degree-3 identities across all 20 monomials, proving unconditionally for all general 3-outcome POVMs on $\mathbb{C}^3$:
$$p \le \frac{629160673}{900000000} \approx 0.699067414444. \qquad \square$$

---

## 3. Proof of Theorem 4 (Extremal POVM Classification & Ruling Out Non-$(1,1,1)$ Projective Types)

By the characterization of extremal POVMs (Parthasarathy 1999; D'Ariano-Presti-Perinotti 2005), a 3-outcome POVM $\{M_0, M_1, M_2\}$ on $\mathbb{C}^3$ with ranks $(r_0, r_1, r_2)$ is extremal if and only if the Hermitian operator subspaces $\mathcal{L}_h(\mathrm{supp}(M_a))$ are linearly independent in $\mathcal{L}_h(\mathbb{C}^3)$, requiring $\sum r_a^2 \le 9$ and $\sum r_a \ge 3$. The tuples $(2, 2, 1)$ and $(2, 2, 0)$ fail linear independence because any two 2-dimensional subspaces of $\mathbb{C}^3$ intersect nontrivially. Hence every extremal 3-outcome POVM on $\mathbb{C}^3$ has rank tuple $(1, 1, 1)$, $(2, 1, 0)$, $(3, 0, 0)$, or $(2, 1, 1)$ (a direct sum of a rank-1 projector and an extremal rank-1 qubit 3-outcome POVM on $\mathbb{C}^2$).

1. **Type $(2, 1, 0)$:** Evaluating the exact Theorem 1 single-effect defect on the spectra $(1, 1, 0)$, $(1, 0, 0)$, $(0, 0, 0)$ directly in `verify_certificate.py` yields
   $$p \le \frac{629160673}{900000000} + \frac{D_c(1,1,0) + D_c(1,0,0) + D_c(0,0,0)}{81} = \frac{156002191}{225000000} \approx 0.693343071111 < p_{\mathrm{MUB}}.$$
2. **Type $(3, 0, 0)$:** If $M_{0|1} = I_3$ and $M_{1|1} = M_{2|1} = 0$, then $\sum_x \lambda_{\max}(S_x) = 9 + 3\sum_{b,c=0}^2 \lambda_{\max}(M_{b|2} + M_{c|3})$. By the exact 2-to-1 qutrit QRAC bound (FMT Corollary 1 for $n = 2, d = 3$), $\sum_{b,c} \lambda_{\max}(M_{b|2} + M_{c|3}) \le 9 + 3\sqrt{3}$, giving
   $$p \le \frac{9 + 3(9 + 3\sqrt{3})}{81} = \frac{4 + \sqrt{3}}{9} < \frac{4 + 174/100}{9} = \frac{287}{450} \approx 0.637777777778 < p_{\mathrm{MUB}}. \qquad \square$$

---

## 4. Proof of Theorem 2 (Exact Zero-Sum Identity, $\mathfrak{su}(3)$ Cartan Identity, and Zero-Sampling Level-4 Lower Bound on $F$)

Restrict to three orthonormal bases $\{P_a\}, \{Q_b\}, \{R_c\}$ on $\mathbb{C}^3$. Put $u_{ab} = \mathrm{Tr}(P_a Q_b)$, $v_{bc} = \mathrm{Tr}(Q_b R_c)$, $w_{ca} = \mathrm{Tr}(R_c P_a)$, $q_{abc} = \mathrm{Tr}(S_{abc}^2) = 3 + 2(u_{ab} + v_{bc} + w_{ca})$, and $d_{abc} = \det(S_{abc})$.

**Lemma 2 (Triple-Product Identity).** *For any three rank-1 projectors $P, Q, R$ on $\mathbb{C}^3$ with $S = P + Q + R$,*
$$\det(S) + \frac{1}{2}(\mathrm{Tr}(S^2) - 5) = 2\operatorname{Re}\mathrm{Tr}(P Q R).$$

*Proof.* Expanding $\mathrm{Tr}((P+Q+R)^3) = 3 + 6(u+v+w) + 6\operatorname{Re}\mathrm{Tr}(PQR) = 3q - 6 + 6\operatorname{Re}\mathrm{Tr}(PQR)$ and substituting into Newton's identity $6d = 27 - 9q + 2\mathrm{Tr}(S^3) = 15 - 3q + 12\operatorname{Re}\mathrm{Tr}(PQR)$ yields $d + \frac{1}{2}(q - 5) = 2\operatorname{Re}\mathrm{Tr}(PQR)$. $\square$

**Lemma 3 (Exact Zero-Sum Identity).** *For any three orthonormal bases $\{P_a\}, \{Q_b\}, \{R_c\}$ on $\mathbb{C}^3$,*
$$\sum_{a,b,c=0}^2 \Big(6(q_{abc} - 5)d_{abc} + (q_{abc} - 5)^2\Big) = 0.$$

*Proof.* By Lemma 2, $6 d_{abc} + 3(q_{abc} - 5) = 12\operatorname{Re}\mathrm{Tr}(P_a Q_b R_c)$. Multiply by $(q_{abc} - 5) = 2(u_{ab} + v_{bc} + w_{ca} - 1)$ and sum over $(a, b, c) \in \{0, 1, 2\}^3$. Since $\sum_c R_c = I_3$,
$$\sum_{a,b,c} u_{ab}\operatorname{Re}\mathrm{Tr}(P_a Q_b R_c) = \sum_{a,b} u_{ab}\mathrm{Tr}(P_a Q_b) = \sum_{a,b} u_{ab}^2,$$
and analogously for $v_{bc}$ and $w_{ca}$, while $\sum_{a,b,c}\operatorname{Re}\mathrm{Tr}(P_a Q_b R_c) = \mathrm{Tr}(I_3^3) = 3$. Thus
$$\sum_{a,b,c} (q_{abc} - 5)\big(6 d_{abc} + 3(q_{abc} - 5)\big) = 24\Big(\sum_{a,b} u_{ab}^2 + \sum_{b,c} v_{bc}^2 + \sum_{c,a} w_{ca}^2 - 3\Big).$$
On the other hand, since $\sum_{a,b,c}(u_{ab} - \frac{1}{3}) = 0$ and $\sum_{a,b,c}(u_{ab} - \frac{1}{3})(v_{bc} - \frac{1}{3}) = 0$,
$$\sum_{a,b,c} (q_{abc} - 5)^2 = 4\sum_{a,b,c}\Big((u_{ab} - \tfrac{1}{3})^2 + (v_{bc} - \tfrac{1}{3})^2 + (w_{ca} - \tfrac{1}{3})^2\Big) = 12\Big(\sum_{a,b} u_{ab}^2 + \sum_{b,c} v_{bc}^2 + \sum_{c,a} w_{ca}^2 - 3\Big).$$
Hence $\sum (q_{abc}-5)(6 d_{abc} + 3(q_{abc}-5)) = 2\sum (q_{abc}-5)^2$, and subtracting $2\sum(q_{abc}-5)^2$ from both sides yields $\sum (6(q_{abc}-5)d_{abc} + (q_{abc}-5)^2) = 0$. $\square$

### 4.1. $\mathfrak{su}(3)$ Cartan-Subalgebra Identity for $F(P, Q, R)$

Let $\Pi_1, \Pi_2, \Pi_3$ be the three rank-2 orthogonal projectors onto the Cartan subalgebras $\mathrm{span}\{P_a - \frac{1}{3}I_3\}$, $\mathrm{span}\{Q_b - \frac{1}{3}I_3\}$, $\mathrm{span}\{R_c - \frac{1}{3}I_3\}$ inside $\mathfrak{su}(3)$ (with inner product $\langle X, Y\rangle = \mathrm{Tr}(XY)$), and let $d_{ijk} = \frac{1}{2}\mathrm{Tr}(\{T_i, T_j\}T_k)$ be the symmetric structure constants of $\mathfrak{su}(3)$. Expanding $P_a = \frac{1}{3}I_3 + \tilde{P}_a$ yields
$$F(P, Q, R) = \sum_{a,b,c=0}^2 \big(2\operatorname{Re}\mathrm{Tr}(P_a Q_b R_c)\big)^2 = \frac{4}{3} + \frac{4}{3}\sum_{1 \le y < y' \le 3} \mathrm{Tr}(\Pi_y \Pi_{y'}) + 2\|(\Pi_1 \otimes \Pi_2 \otimes \Pi_3) d\|_F^2,$$
which immediately gives $F \ge 4/3$ and $F_{\mathrm{MUB}} = 2$.

### 4.2. Zero-Sampling Level-4 ($N = 511$) Exact Rational Certificate for $F(P, Q, R) \ge \frac{769}{500}$

Let $\mathcal{W}$ be the set of $N = 511$ reduced words of length $\le 4$ in $\{P_0, P_1, Q_0, Q_1, R_0, R_1\}$ (no adjacent tokens from the same basis). Let $G = (S_3^3 \rtimes S_3) \times \mathbb{Z}_2$ (order 2592) act by basis permutations, outcome permutations, and transposition $M \mapsto M^T$ (which reverses all trace factors simultaneously). For any triple of orthonormal bases $(P, Q, R)$, the $G$-averaged orbit variables $x_{\mathcal{O}} := \frac{1}{|G|}\sum_{g \in G} \mathrm{val}(g \cdot \mathcal{O}) \in \mathbb{R}$ satisfy:
1. $x_{()} = 1$ and $F(P, Q, R) = 54 x_{\mathrm{orb}(T^2)} + 54 x_{\mathrm{orb}(T\bar{T})}$ where $T = \mathrm{Tr}(P_0 Q_0 R_0)$.
2. For any integer vector $v \in \mathbb{Z}^{511}$,
   $$s(v) := \sum_{i,j=0}^{510} v_i v_j c_{ij} x_{\mathrm{orb}(w_i^\dagger w_j)} = \frac{1}{|G|}\sum_{g \in G} \Big\|\sum_{i=0}^{510} v_i w_i(g(P, Q, R))\Big\|_F^2 \ge 0,$$
   where $(c_{ij}, \mathrm{orb}(w_i^\dagger w_j))$ is computed purely symbolically using only $P_{a|y} P_{b|y} = \delta_{ab} P_{a|y}$, $\mathrm{Tr}(I_3) = 3$, $\mathrm{Tr}(P_{a|y}) = 1$, and rank-1 splitting $\mathrm{Tr}(P_{a|y} X P_{a|y} Y) = \mathrm{Tr}(P_{a|y} X)\mathrm{Tr}(P_{a|y} Y)$.
3. Substituting $\sum_{a'=0}^2 P_{a'|y} = I_3$ at any position of any trace factor in any orbit produces 1015 exact integer-coefficient Unified Type I relations $\mathcal{I}_j(x) = 0$ over 398 closed orbits (two passes, zero numerical sampling, zero Cayley-Hamilton).

In `verify_certificate.py`, 13 integer vectors $v_k \in \mathbb{Z}^{511}$ with strictly positive exact rational weights $d_k > 0$ and 184 exact rational multipliers $\lambda_j \in \mathbb{Q}$ satisfy
$$54 x_{\mathrm{orb}(T^2)} + 54 x_{\mathrm{orb}(T\bar{T})} - \frac{769}{500} x_{()} = \sum_{k=1}^{13} d_k s(v_k) + \sum_j \lambda_j \mathcal{I}_j(x)$$
identically on all 398 orbits (0 / 398 mismatches in pure `Fraction` arithmetic), proving $F(P, Q, R) \ge \frac{769}{500} = 1.538$. $\square$

---

## 5. Proof of Theorem 3 (Exact Rational Projective Upper Bound Breaking FMT Table 1)

Parameterize the ordered eigenvalue simplex $0 \le \lambda_3 \le \lambda_2 \le \lambda_1$, $\lambda_1 + \lambda_2 + \lambda_3 = 3$ by $(x, y, z) \in \mathbb{R}_{\ge 0}^3$, $x + y + z = 3$ via $\lambda_3 = x/3$, $\lambda_2 = x/3 + y/2$, $\lambda_1 = x/3 + y/2 + z$. Using $\sum 1 = 27$, $\sum q_x = 135$, $\sum d_x = 6$, Lemma 3 ($\sum(6(q_x-5)d_x + (q_x-5)^2) = 0$), and Theorem 2 ($F \ge C = 769/500$), for any $a \in \mathbb{Q}^5$ with $a_3 \ge 0$ such that the degree-6 homogenized polynomial
$$H_B(x, y, z) := a_0 + a_1 q + a_2 d - a_3\Big(d + \frac{q-5}{2}\Big)^2 + a_4\big(6(q-5)d + (q-5)^2\big) - \lambda_1$$
admits an exact weighted SOS decomposition $H_B = m_3^T Q_0 m_3 + xy(m_2^T Q_{xy} m_2) + yz(m_2^T Q_{yz} m_2) + zx(m_2^T Q_{zx} m_2) + \sum r_\alpha x^{\alpha_1} y^{\alpha_2} z^{\alpha_3}$ with $Q_0, Q_{xy}, Q_{yz}, Q_{zx} \succeq 0$ and $r_\alpha \ge 0$, we obtain
$$p \le \frac{27 a_0 + 135 a_1 + 6 a_2 - C a_3}{81}.$$
`verify_certificate.py` certifies all four PSD matrices ($10 \times 10$ and three $6 \times 6$) via exact rational $LDL^T$, all 28 nonnegative remainders, $a_3 \ge 0$, and the exact polynomial identity across all 28 degree-6 monomials, proving unconditionally for all rank-1 projective measurements on $\mathbb{C}^3$:
$$p \le \frac{56577444049273}{81000000000000} \approx 0.698486963571 < 0.69853 \text{ (FMT Table 1)} < 0.69888279 \text{ (UTP ceiling)}. \qquad \square$$

---

## 6. Proof of Theorem 5 (Exact Algebraic MUB Benchmark over $\mathbb{Q}(\omega)$)

Working in $\mathbb{Q}(\omega)$ ($\omega^2 + \omega + 1 = 0$), `verify_certificate.py` constructs the exact projectors of the three Weyl-Heisenberg MUBs, verifies orthonormality, completeness, and mutual unbiasedness ($|\langle u|v\rangle|^2 = 1/3$), certifies all 27 characteristic polynomials (9 with $t(t-1)(t-2)$, 18 with $t(t-1)(t-2) - 1/3$), $F_{\mathrm{MUB}} = 2$, Zero-Sum $= 0$, and isolates the unique real root $r > 1$ of $3r^3 - 3r - 1 = 0$ on $[1.1371580426, 1.1371580427]$ (by sign change and $f'(r) = 9r^2 - 3 \ge 6 > 0$), giving $p_{\mathrm{MUB}} = \frac{4+2r}{9} \in [0.697146231688, 0.697146231711]$. $\square$
