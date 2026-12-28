# Proof of Rigorous Rational Lower Bounds for PC-91218

## Problem Statement and Target Quantities

For a quadruple $E = \{E_{a|x}\}_{x \in \{0,1,2,3\}}$ of positive operator-valued measures (POVMs) on $\mathbb{C}^3$ with arbitrary finite outcome sets $\mathcal{A}_x$ ($E_{a|x} \succeq 0$, $\sum_{a \in \mathcal{A}_x} E_{a|x} = I_3$), the incompatibility robustness under general (arbitrary POVM) noise is

$$
\eta_g(E) := \sup \Big\{ \eta \in [0, 1] : \exists \text{ parent POVM } \{G_{\vec a}\}_{\vec a \in \prod_x \mathcal{A}_x} \text{ and noise POVMs } \{N_{a|x}\} \text{ s.t. } \sum_{\vec a : a_x = a} G_{\vec a} = \eta E_{a|x} + (1 - \eta) N_{a|x}\ \forall a, x \Big\}.
$$

Equivalently, $\eta_g(E)$ is the largest $\eta \in [0, 1]$ for which there exists a parent POVM $\{G_{\vec a}\}$ satisfying the marginal operator inequalities $\sum_{\vec a : a_x = a} G_{\vec a} \succeq \eta E_{a|x}$ for all $x \in \{0,1,2,3\}$ and $a \in \mathcal{A}_x$ (since defining $N_{a|x} := (1-\eta)^{-1}(\sum_{\vec a : a_x = a} G_{\vec a} - \eta E_{a|x}) \succeq 0$ automatically gives $\sum_a N_{a|x} = I_3$).

The open problem **PC-91218** asks whether

$$
H_4^g(3) := \inf_{E} \eta_g(E) \stackrel{?}{=} \frac{3 + \sqrt{5}}{8} \approx 0.6545084972,
$$

the exact value attained by four mutually unbiased bases (MUBs) in $\mathbb{C}^3$.

Prior to this work:
- **Analytic lower bound (Designolle, *New J. Phys.* 28, 064509 (2026), arXiv:2509.10381, Eq. (41)):** $H_4^g(3) \ge \frac{5+\sqrt{7}}{12} \approx 0.63714594$.
- **Dimension-free SOS barrier (Designolle and Farkas, arXiv:2609.20728 (2026), Table I; Ganz, Dec 2026):** The dimension-free universal sum-of-squares hierarchy (using only $Q_x^2 = Q_x$ and $\mathbb{E}[Q_x] = \frac{1}{3} I$, without $d=3$-specific polynomial identities) gives the numerical level-4 entry $\chi_{4,4}^g(3) \approx 0.64656$, saturating at $\frac{\lambda_{4,3}}{4} = \frac{1 + \cos(\pi/9)}{3} \approx 0.6465642069$, where $\lambda_{4,3}$ is the largest real root of the average characteristic polynomial $\mu_{4,3}(z) = z^3 - 4z^2 + 4z - \frac{8}{9}$.

---

## Main Certified Theorems

All theorems below are proved unconditionally over $\mathbb{Q}$ (and $\mathbb{Q}(\omega, \sqrt{5})$ for the MUB benchmark) and independently verified with zero floating-point arithmetic by `verify_certificate.py` (`20/20` positive certificates, `12/12` adversarial negative controls, fail-closed exit code `2` under `python3 -O`).

### Theorem 1 (Exact MUB Upper Bound and Average Characteristic Polynomial)
Four qutrit MUBs achieve exact general-noise incompatibility robustness

$$
H_4^g(3) \le \eta_g(\mathrm{MUB}_4(3)) = \frac{3 + \sqrt{5}}{8}.
$$

Moreover, the 81 sum operators $T_{\vec a} = \sum_{x=0}^3 Q_{a_x|x}$ decompose into 9 operators with characteristic polynomial $z^3 - 4z^2 + 4z = z(z-2)^2$ and 72 operators with characteristic polynomial $z^3 - 4z^2 + 4z - 1 = (z-1)(z^2 - 3z + 1)$, whose exact average is

$$
\mu_{4,3}(z) := \frac{1}{81} \sum_{\vec a \in \{0,1,2\}^4} \det(z I_3 - T_{\vec a}) = z^3 - 4z^2 + 4z - \frac{8}{9}.
$$

*Proof.* Construct the four qutrit MUBs explicitly over $\mathbb{Q}(\omega)$ ($\omega^2 + \omega + 1 = 0$) as in `build_qutrit_mubs()` of `verify_certificate.py`. Direct exact arithmetic over $\mathbb{Q}(\omega)$ confirms $Q_{a|x}^\dagger = Q_{a|x}$, $Q_{a|x}^2 = Q_{a|x}$, $\operatorname{tr}(Q_{a|x}) = 1$, $\sum_{a=0}^2 Q_{a|x} = I_3$, and $\operatorname{tr}(Q_{a|x} Q_{b|y}) = \frac{1}{3}$ for all $x \ne y$ (certificate **P01**). Evaluating $\det(z I_3 - T_{\vec a})$ via Newton's identities over $\mathbb{Q}$ gives the exact orbit counts $9$ and $72$ and the average $\mu_{4,3}(z)$ (**P02**, **P04**). For each of the 72 extremal tuples with largest eigenvalue $L_{\mathrm{MUB}} = \frac{3+\sqrt{5}}{2}$, the spectral projector $P_{\vec a} = (T_{\vec a} - I_3)(T_{\vec a} - (3 - L_{\mathrm{MUB}}) I_3) / ((L_{\mathrm{MUB}} - 1)(2 L_{\mathrm{MUB}} - 3))$ is verified over $\mathbb{Q}(\omega, \sqrt{5})$ to satisfy $P_{\vec a}^2 = P_{\vec a}$, $\operatorname{tr}(P_{\vec a}) = 1$, and $T_{\vec a} P_{\vec a} = L_{\mathrm{MUB}} P_{\vec a}$. Setting $G_{\vec a} := \frac{1}{24} P_{\vec a}$ on these 72 tuples (and $0$ on the remaining 9) gives $\sum_{\vec a} G_{\vec a} = I_3$ and exact depolarizing marginals $\sum_{\vec a : a_x = a} G_{\vec a} = \frac{3+\sqrt{5}}{8} Q_{a|x} + \frac{5-\sqrt{5}}{16}(I_3 - Q_{a|x})$ (**P03**). By standard SDP duality, since $\max_{\vec a} \|T_{\vec a}\|_\infty = L_{\mathrm{MUB}}$, any parent POVM satisfies $\sum_{x,a} \operatorname{tr}(Q_{a|x} \sum_{\vec a : a_x = a} G_{\vec a}) = \sum_{\vec a} \operatorname{tr}(T_{\vec a} G_{\vec a}) \le L_{\mathrm{MUB}} \operatorname{tr}(I_3) = 3 L_{\mathrm{MUB}}$, while the marginal inequality yields $\ge 12 \eta$, so $\eta \le L_{\mathrm{MUB}} / 4 = \frac{3+\sqrt{5}}{8}$, closing the duality gap to zero. $\square$

---

### Lemma 1 (Reduction to Isotropic Rank-1 Measures on $\mathbb{C}P^2$)
Let $E = \{E_{a|x}\}_{x=0}^3$ be any quadruple of POVMs on $\mathbb{C}^3$ with finite outcome counts. Then there exist four finite discrete probability measures $\mu_x = \sum_{r} w_{r|x} \delta_{Q_{r|x}}$ on the set of rank-1 orthogonal projections $Q_{r|x} \in \mathcal{P}_1(\mathbb{C}^3)$ satisfying the isotropy condition

$$
\mathbb{E}_{Q_x \sim \mu_x}[Q_x] = \sum_{r} w_{r|x} Q_{r|x} = \frac{1}{3} I_3 \qquad (x \in \{0,1,2,3\})
$$

such that $\eta_g(E) \ge \eta_g(\tilde{E})$, where $\tilde{E}_{r|x} := 3 w_{r|x} Q_{r|x}$.

*Proof.* Spectral decomposition writes each nonzero effect as $E_{a|x} = \sum_{k=1}^{\operatorname{rank}(E_{a|x})} \lambda_{a,k|x} Q_{a,k|x}$ with $\lambda_{a,k|x} > 0$ and rank-1 projections $Q_{a,k|x}$. Setting $w_{a,k|x} := \lambda_{a,k|x} / 3$ gives $\sum_{a,k} w_{a,k|x} Q_{a,k|x} = \frac{1}{3} \sum_a E_{a|x} = \frac{1}{3} I_3$, and taking traces gives $\sum_{a,k} w_{a,k|x} = 1$. Any parent POVM $\{\tilde{G}_{(a_x, k_x)}\}$ for the refined rank-1 POVM $\tilde{E}$ at visibility $\eta$ coarse-grains via $G_{\vec a} := \sum_{\vec k} \tilde{G}_{(a_x, k_x)}$ to a valid parent POVM for $E$ at the same visibility $\eta$, because summing $\sum_{\dots} \tilde{G} \succeq \eta \tilde{E}_{a,k|x}$ over $k$ yields $\sum_{\vec a : a_x = a} G_{\vec a} \succeq \eta E_{a|x}$. (Furthermore, since $\dim_{\mathbb{R}} \mathcal{H}_3 = 9$, Carathéodory's theorem bounds extremal POVM outcome counts by $9$; **P20**.) $\square$

---

### Lemma 2 (Universal $S_4/S_3$-Equivariant Sum-of-Squares Reduction)
Let $\mathcal{W}$ be a finite $S_4$-invariant set of words in the alphabet $\{0, 1, 2, 3\}$ with no adjacent repeated letters, and for any quadruple of rank-1 projections $Q = (Q_0, Q_1, Q_2, Q_3)$ let $v(Q)$ be the column vector of matrix words $W_i(Q) = \prod_{t} Q_{w_{i,t}}$ ($w_i \in \mathcal{W}$). Suppose there exist:
1. an $S_4$-invariant real symmetric positive definite matrix $G_4 \succ 0$ of size $|\mathcal{W}| \times |\mathcal{W}|$, and
2. an $S_3$-invariant (fixing index $0$) real symmetric positive definite matrix $G_3 \succ 0$ of size $|\mathcal{W}| \times |\mathcal{W}|$,

defining the operator-valued Hermitian squares

$$
F(Q) := \sum_{i,j \in \mathcal{W}} (G_4)_{ij} W_i(Q)^\dagger W_j(Q) \succeq 0, \qquad
H(Q) := \sum_{i,j \in \mathcal{W}} (G_3)_{ij} W_i(Q)^\dagger W_j(Q) \succeq 0,
$$

such that for every quadruple of independent isotropic probability measures $\mu_0, \mu_1, \mu_2, \mu_3$ on $\mathcal{P}_1(\mathbb{C}^3)$,

$$
\mathbb{E}_{Q_0, Q_1, Q_2, Q_3}[F(Q)] = \frac{1}{3} I_3, \qquad
\mathbb{E}_{Q_1, Q_2, Q_3}[F(Q) - H(Q) \mid Q_0] = \eta Q_0.
$$

Then $H_4^g(3) \ge \eta$.

*Proof.* By Lemma 1 it suffices to bound $\eta_g(\tilde{E})$ for $\tilde{E}_{r|x} = 3 w_{r|x} Q_{r|x}$ with $\sum_r w_{r|x} Q_{r|x} = \frac{1}{3} I_3$. Define

$$
G_{\vec r} := 3 \left(\prod_{x=0}^3 w_{r_x|x}\right) F(Q_{r_0|0}, Q_{r_1|1}, Q_{r_2|2}, Q_{r_3|3}).
$$

Since $G_4 \succ 0$, $F(Q) \succeq 0$ for every $Q$, hence $G_{\vec r} \succeq 0$. Summing over $\vec r$ gives $\sum_{\vec r} G_{\vec r} = 3\,\mathbb{E}[F] = I_3$, so $\{G_{\vec r}\}$ is a valid parent POVM. For $x = 0$ and any outcome $r_0$,

$$
\sum_{\vec r : r_0 = r} G_{\vec r} = 3 w_{r|0} \mathbb{E}_{1,2,3}[F(Q) \mid Q_{r|0}] = 3 w_{r|0} \big(\eta Q_{r|0} + \mathbb{E}_{1,2,3}[H(Q) \mid Q_{r|0}]\big) \succeq \eta (3 w_{r|0} Q_{r|0}) = \eta \tilde{E}_{r|0},
$$

since $H(Q) \succeq 0$ pointwise. By $S_4$-invariance of $G_4$, the identical bound holds for $x \in \{1, 2, 3\}$. Hence $\eta_g(\tilde{E}) \ge \eta$ for all quadruples of qutrit POVMs. $\square$

---

### Rational $S_4$ and $S_3$ Irreducible Block Decomposition (Zero Square Roots)
Every irreducible representation $\rho$ of $S_4$ (dimensions $1, 1, 2, 3, 3$) and $S_3$ (dimensions $1, 1, 2$) is realized over $\mathbb{Z}$ via the trivial, sign, quotient-$S_3$ standard, standard, and sign-twisted standard representations $R_\rho(g) \in \mathbb{Z}^{d_\rho \times d_\rho}$. Defining the integer symmetric positive definite intertwiner Gram matrix $K_\rho \propto \sum_{g \in G} R_\rho(g) R_\rho(g)^T$ (satisfying $R_\rho(g) K_\rho R_\rho(g)^T = K_\rho$ for all $g \in G$) and integer equivariant isotypic basis matrices $U_{\rho, a} \in \mathbb{Z}^{|\mathcal{W}| \times m_\rho}$ (satisfying $P(g) U_{\rho, a} = \sum_c R_\rho(g)_{c,a} U_{\rho, c}$), any matrix of the form

$$
G = \sum_{\rho} \sum_{a,b=1}^{d_\rho} (K_\rho)_{a,b}\, U_{\rho, a} B_\rho U_{\rho, b}^T
$$

with rational symmetric matrices $B_\rho \in \mathbb{Q}^{m_\rho \times m_\rho}$ is automatically $G$-invariant, rational, and positive definite whenever every $K_\rho \succ 0$ and every $B_\rho \succ 0$ (since $K_\rho \otimes B_\rho \succ 0$). Strict positive definiteness of each $K_\rho$ and $B_\rho$ is certified over $\mathbb{Q}$ by exact rational $LDL^T$ factorization with strictly positive diagonal pivots $D_{ii} > 0$.

---

### Theorem 2 (Exact Dimension-Free Level-3 Certification, $N = 53$)
Using only the dimension-free projection and isotropy rules $Q_x^2 = Q_x$ and $\mathbb{E}[Q_x] = \frac{1}{3} I$ (zero $d=3$-specific identities), the universal SOS hierarchy at degree $3$ ($|\mathcal{W}_{53}| = 53$) satisfies

$$
\chi_4^g(3) \ge \frac{161641}{250000} = 0.646564 \qquad (\text{and hence } H_4^g(3) \ge 0.646564).
$$

*Proof.* On $\mathcal{W}_{53}$ (all $53$ reduced words of length $\le 3$), the rational $S_4$-irrep multiplicities are $(m_{\text{triv}}, m_{\text{sign}}, m_{\text{2d}}, m_{\text{std}}, m_{\text{std}_s}) = (5, 1, 4, 8, 5)$ and the $S_3$-irrep multiplicities are $(13, 6, 17)$ (**P07**). For the explicit exact rational blocks $B_{4,\rho}, B_{3,\sigma}$ embedded in `verify_certificate.py`:
1. Every block passes exact rational $LDL^T$ factorization with strictly positive pivots (**P08**, **P09**).
2. Under pure word-by-word expectation reduction (iteratively replacing any letter $x$ appearing once in a word by $\frac{1}{3} I$ and collapsing adjacent repeats $Q_x^2 = Q_x$), all $157$ reduced normalization word monomials vanish identically except the empty word $I$, which has exact coefficient $\frac{1}{3}$ (**P10**).
3. Similarly, all $257$ reduced marginal word monomials in $\mathbb{E}_{1,2,3}[F_{53} - H_{53} \mid Q_0]$ vanish identically except $Q_0$, which has exact coefficient $\frac{161641}{250000}$ (**P11**).

By Lemma 2, this certifies $\chi_4^g(3) \ge \frac{161641}{250000} = 0.646564$ unconditionally over $\mathbb{Q}$, rigorously certifying the numerical level-4 entry $0.64656$ reported in Table I of Designolle and Farkas (arXiv:2609.20728). $\square$

---

### Theorem 3 (First Rigorous Breaking of the Dimension-Free Barrier for $d = 3$, $N = 77$)
For all quadruples of qutrit POVMs on $\mathbb{C}^3$,

$$
H_4^g(3) \ge \frac{81}{125} = 0.648 > \frac{1 + \cos(\pi/9)}{3} \approx 0.6465642069 > \frac{5 + \sqrt{7}}{12} \approx 0.63714594.
$$

*Proof.* Take the $S_4$-invariant basis $\mathcal{W}_{77} := \mathcal{W}_{53} \cup \{ (\pi(0), \pi(1), \pi(2), \pi(3)) : \pi \in S_4 \}$ of size $77$. The $S_4$-irrep multiplicities are $(6, 2, 6, 11, 8)$ and the $S_3$-irrep multiplicities are $(17, 10, 25)$ (**P12**).

We augment the dimension-free word rules with three exact algebraic identities valid for all rank-1 projections $Q_0, Q_1, Q_2, Q_3 \in \mathcal{P}_1(\mathbb{C}^3)$:
1. **Rank-1 trace splitting:** $Q_x M Q_x = \operatorname{tr}(Q_x M) Q_x$ and $\operatorname{tr}(Q_x A Q_x B) = \operatorname{tr}(Q_x A) \operatorname{tr}(Q_x B)$, together with $\operatorname{tr}(Q_x) = 1$ and $\operatorname{tr}(I_3) = 3$.
2. **Polarized $3 \times 3$ Cayley–Hamilton identity:** For any $3 \times 3$ matrices $A, B, C$,
   $$
   \mathrm{CH}(A, B, C) := \sum_{\sigma \in S_3} \left[ X_1 X_2 X_3 - \operatorname{tr}(X_1) X_2 X_3 + \frac{1}{2}\big(\operatorname{tr}(X_1)\operatorname{tr}(X_2) - \operatorname{tr}(X_1 X_2)\big) X_3 - \frac{1}{6}\big(\operatorname{tr}(X_1)\operatorname{tr}(X_2)\operatorname{tr}(X_3) - 3\operatorname{tr}(X_1)\operatorname{tr}(X_2 X_3) + 2\operatorname{tr}(X_1 X_2 X_3)\big) I_3 \right] = 0,
   $$
   where $(X_1, X_2, X_3) = (A, B, C)_{\sigma}$. We apply this to $(Q_0, Q_1, Q_2)$ and $(Q_0, Q_1, Q_2 Q_3)$, multiplied on left and right by words $L, R$.
3. **Vanishing $4 \times 4$ Gram determinant:** Any four unit vectors $|v_0\rangle, |v_1\rangle, |v_2\rangle, |v_3\rangle \in \mathbb{C}^3$ are linearly dependent, so their Gram matrix $G_{ij} = \langle v_i | v_j \rangle$ has $\det(G) = \sum_{\sigma \in S_4} \operatorname{sgn}(\sigma) \prod_{c \in \operatorname{cyc}(\sigma)} \operatorname{tr}\big(\prod_{i \in c} Q_i\big) = 0$.

Each of these $100$ raw operator polynomials $L \cdot Z(Q) \cdot R$ vanishes identically on $\mathcal{P}_1(\mathbb{C}^3)^4$ (independently checked over $\mathbb{Q}$ on explicit rational $3 \times 3$ projections in **P15**; and shown to fail in $d = 4$ in negative controls **N08** and **N09**). Taking expectations over isotropic measures and symmetrizing over $S_4$ (respectively $S_3$ fixing $Q_0$) yields $15$ exact $S_4$-invariant zero-identities $Z^{\text{norm}}_j$ and $82$ exact $S_3$-invariant zero-identities $Z^{\text{marg}}_j$ (**P16**).

For the explicit exact rational blocks $B_{4,\rho}, B_{3,\sigma}$ and exact rational multipliers $\lambda_{n,j}, \lambda_{m,j} \in \mathbb{Q}$ embedded in `verify_certificate.py`:
1. All $5$ $S_4$-irrep blocks $B_{4,\rho}$ and all $3$ $S_3$-irrep blocks $B_{3,\sigma}$ pass exact rational $LDL^T$ factorization with strictly positive pivots (**P13**, **P14**).
2. Across all $733$ canonical trace-word monomials,
   $$
   \mathbb{E}_{0,1,2,3}[F_{77}(Q)] - \sum_{j=1}^{15} \lambda_{n,j} Z^{\text{norm}}_j(Q) = \frac{1}{3} I_3
   $$
   holds identically over $\mathbb{Q}$ (**P17**). Since every $Z^{\text{norm}}_j(Q) = 0$ on $\mathcal{P}_1(\mathbb{C}^3)^4$, this implies $\mathbb{E}_{0,1,2,3}[F_{77}(Q)] = \frac{1}{3} I_3$.
3. Across all $1013$ canonical trace-word monomials,
   $$
   \mathbb{E}_{1,2,3}[F_{77}(Q) - H_{77}(Q) \mid Q_0] - \sum_{j=1}^{82} \lambda_{m,j} Z^{\text{marg}}_j(Q) = \frac{81}{125} Q_0
   $$
   holds identically over $\mathbb{Q}$ (**P18**). Since every $Z^{\text{marg}}_j(Q) = 0$ on $\mathcal{P}_1(\mathbb{C}^3)^4$, this implies $\mathbb{E}_{1,2,3}[F_{77}(Q) - H_{77}(Q) \mid Q_0] = \frac{81}{125} Q_0$.

By Lemma 2, $H_4^g(3) \ge \frac{81}{125} = 0.648$.

Finally, to prove $\frac{81}{125} > \frac{1 + \cos(\pi/9)}{3}$ purely over $\mathbb{Q}$ without trigonometry: substituting $z = \frac{4}{3}(1 + \cos\theta)$ into $\mu_{4,3}(z) = z^3 - 4z^2 + 4z - \frac{8}{9}$ yields $\frac{16}{27}(\cos 3\theta - \frac{1}{2})$, whose largest real root is $\lambda_{4,3} = \frac{4}{3}(1 + \cos(\pi/9)) > 2$. Since $\mu_{4,3}'(z) = 3z^2 - 8z + 4 = (3z - 2)(z - 2) > 0$ for all $z > 2$ and $\mu_{4,3}(2) = -\frac{8}{9} < 0$, any rational $q > \frac{1}{2}$ satisfies $q > \frac{1 + \cos(\pi/9)}{3}$ if and only if $\mu_{4,3}(4q) > 0$. Exact evaluation gives $\mu_{4,3}(4 \cdot \frac{81}{125}) = \mu_{4,3}(\frac{324}{125}) > 0$ (**P04**, **P05**), completing the proof. Moreover, $\frac{81}{125}$ closes over $62\%$ of the analytic gap between Designolle's $\frac{5+\sqrt{7}}{12}$ and the MUB benchmark $\frac{3+\sqrt{5}}{8}$ (**P06**). $\square$

---

## Non-Certified Numerical Context (Higher Levels and Counterexample Search)

To clarify what remains open for PC-91218, we also record uncertified floating-point numerical explorations (not used in any proof above):
- **Higher-degree $d=3$ SOS hierarchy:** Solving the numerical $d=3$ SOS SDP on larger $S_4$-invariant word bases gives $\eta \approx 0.650451$ ($N=125$), $\eta \approx 0.653142$ (full degree 4, $N=161$, closing $92.1\%$ of the gap), and $\eta \approx 0.653779$ (partial degree 5, $N=209$, closing $95.8\%$ of the gap, still $7.3 \times 10^{-4}$ below $\frac{3+\sqrt{5}}{8}$). This smooth asymptotic approach indicates that polynomial SOS certificates of low degree do not hit $\frac{3+\sqrt{5}}{8}$ exactly.
- **Counterexample searches:** Seesaw SDP optimization over random 3-outcome and 4-outcome qutrit POVMs (13 independent starts) and explicit tests with nonprojective Hesse/random SIC-POVMs all yielded $\eta_g(E) \ge \frac{3+\sqrt{5}}{8}$ (with every seesaw trial converging to $0.65450850$ within $10^{-8}$). No counterexample was found; the conjecture $H_4^g(3) = \frac{3+\sqrt{5}}{8}$ remains open and strongly supported.
