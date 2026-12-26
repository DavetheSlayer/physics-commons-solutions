# Partial Progress on PC-90900: Exact Structural Theorems, Obstructions, and Conditional Reduction for the 2D Approximate Quantum Hammersley–Clifford Conjecture

**Problem:** Physics Commons **PC-90900** (`https://github.com/OpenRSI-Foundation/physics-commons/issues/7732`)  
**Status:** **Partial progress** (5 unconditional structural and obstruction theorems + 1 Exact Conditional Reduction Theorem, certified by `verify_certificate.py` with 18/18 positive certificates and 12/12 adversarial negative controls in pure exact rational/integer arithmetic; the full 2D global trace-norm conjecture remains open).

---

## 0. Setup, Notation, and Exact Contract

For each integer $L \ge 4$, let $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$ denote the periodic two-dimensional square torus ($|\Lambda_L| = L^2$, $|\mathcal{E}(\Lambda_L)| = 2L^2$) with one qubit $\mathcal{H}_x = \mathbb{C}^2$ at each site $x \in \Lambda_L$ and total Hilbert space $\mathcal{H}_{\Lambda_L} = (\mathbb{C}^2)^{\otimes L^2}$. Let $d_{\Lambda_L}(x, y)$ be the $\ell_1$ graph distance on $\Lambda_L$, $d(X, Y) = \min_{x \in X, y \in Y} d_{\Lambda_L}(x, y)$, $\operatorname{diam}(X) = \max_{x, y \in X} d_{\Lambda_L}(x, y)$ (with $\operatorname{diam}(\emptyset) = 0$), and $\partial X = \{x \in X : \exists y \in \Lambda_L \setminus X,\, d_{\Lambda_L}(x, y) = 1\}$.

For any density matrix $\rho$ on $\mathcal{H}_{\Lambda_L}$ and any tripartition $\Lambda_L = A \sqcup B \sqcup C$ (with $A, C \neq \emptyset$, $B$ possibly empty), the quantum conditional mutual information (CMI) is
$$
\mathcal{I}_\rho(A : C \mid B) := S(\rho_{AB}) + S(\rho_{BC}) - S(\rho_{ABC}) - S(\rho_B),
$$
where $S(\sigma) = -\operatorname{Tr}(\sigma \log \sigma)$ uses the natural logarithm and $S(\rho_\emptyset) = 0$. Given $C_0 \in (0, 1)$ and $\xi \in (0, 1)$, a full-rank state $\rho > 0$ on $\mathcal{H}_{\Lambda_L}$ is **$(C_0, \xi)$-globally Markov** if
$$
\mathcal{I}_\rho(A : C \mid B) \le C_0 \min(|\partial A|, |\partial C|) e^{-d(A, C)/\xi}
$$
for **every** tripartition $\Lambda_L = A \sqcup B \sqcup C$ (including non-contractible torus cuts). A Hermitian operator $H = \sum_{X \subseteq \Lambda_L} h_X$ (with $h_X = h_X^\dagger$ supported on $X$) is **$(J, \mu)$-quasilocal** if
$$
\max_{x \in \Lambda_L} \sum_{X \subseteq \Lambda_L : X \ni x} e^{\mu \operatorname{diam}(X)} \|h_X\| \le J,
$$
where $\|\cdot\|$ is the operator norm and $\|O\|_1 = \operatorname{Tr}\sqrt{O^\dagger O}$ is the trace norm.

The open PC-90900 conjecture asks whether for every $C_0, \xi, \varepsilon \in (0, 1)$, there exist $\mu > 0$ and a positive polynomial $p(L) = c L^k$ (independent of $L$ and $\rho$) such that every full-rank $(C_0, \xi)$-globally Markov state $\rho$ on $\Lambda_L$ ($L \ge 4$) admits a $(p(L), \mu)$-quasilocal Hermitian $H$ with $\|\rho - e^{-H}/\operatorname{Tr}(e^{-H})\|_1 \le \varepsilon$.

We prove five unconditional theorems dissecting the exact Markov limit, Möbius modular inversion, spectral-ratio blow-up, 1D-vs-2D recovery budgets, and 2D cycle partition-function obstructions, followed by an Exact Conditional Reduction Theorem isolating the minimal remaining 2D modular-stitching hypothesis.

---

## 1. Theorem 1 (Exact Quantum Hammersley–Clifford, Non-Commuting Marginals, and 2D Triangle-Free Closure)

**Theorem 1.**
1. *(Exact Tripartite Equivalence; Hayden–Jozsa–Petz–Winter 2004, Leifer–Poulin 2008).* Let $\rho_{ABC} > 0$ be a full-rank density matrix on $\mathcal{H}_A \otimes \mathcal{H}_B \otimes \mathcal{H}_C$. The following three conditions are equivalent:
   - (i) $\mathcal{I}_\rho(A : C \mid B) = 0$;
   - (ii) $\rho_{ABC} = \mathcal{R}_{B \to BC}^{\mathrm{Petz}}(\rho_{AB}) := \rho_{BC}^{1/2}\bigl(\rho_B^{-1/2} \rho_{AB} \rho_B^{-1/2} \otimes I_C\bigr)\rho_{BC}^{1/2}$;
   - (iii) $\Phi_\rho(ABC) := \log \rho_{ABC} - \log \rho_{AB} - \log \rho_{BC} + \log \rho_B = 0$ (with implicit tensor identities $I_C, I_A, I_{AC}$).
2. *(Non-Commuting Marginal Witnesses).* Condition (i)–(iii) does **not** imply commutativity of the marginals $\rho_{AB} \otimes I_C$ and $I_A \otimes \rho_{BC}$. Specifically, define the full-rank 2-qubit state $\rho_{AB}$ in the exact rational orthonormal basis
   $$
   |v_1\rangle = \frac{3|00\rangle + 4|11\rangle}{5},\quad
   |v_2\rangle = \frac{4|00\rangle - 3|11\rangle}{5},\quad
   |v_3\rangle = |01\rangle,\quad
   |v_4\rangle = |10\rangle
   $$
   with rational-square eigenvalues
   $$
   \lambda_1 = \left(\frac{40}{77}\right)^2 = \frac{1600}{5929},\quad
   \lambda_2 = \left(\frac{36}{77}\right)^2 = \frac{1296}{5929},\quad
   \lambda_3 = \left(\frac{48}{77}\right)^2 = \frac{2304}{5929},\quad
   \lambda_4 = \left(\frac{27}{77}\right)^2 = \frac{729}{5929}.
   $$
   Then $\rho_B = \operatorname{Tr}_A(\rho_{AB}) = \operatorname{diag}\!\left(\frac{9}{25}, \frac{16}{25}\right)$ also has rational-square eigenvalues, and:
   - On 3 qubits, $\rho_{ABC} := \rho_{AB} \otimes \operatorname{diag}\!\left(\frac{9}{25}, \frac{16}{25}\right)$ satisfies $\mathcal{I}_\rho(A:C|B) = 0$, $\mathcal{R}_{B\to BC}^{\mathrm{Petz}}(\rho_{AB}) = \rho_{ABC}$, and $\Phi_\rho(ABC) = 0$, while
     $$
     \|[\rho_{AB} \otimes I_C,\, I_A \otimes \rho_{BC}]\|_F^2 = \frac{8969527296}{175148681640625} > 0.
     $$
   - On a 4-qubit chain $A - B_1 - B_2 - C$ ($B = B_1 B_2$), the genuinely non-product state $\rho_{AB_1 B_2 C} := \rho_{A B_1} \otimes \rho_{B_2 C}$ (each factor a copy of $\rho_{AB}$) satisfies $\mathcal{I}_\rho(A:C|B) = 0$ and $\Phi_\rho(ABC) = 0$, while both $A$ and $C$ are entangled with $B$ and
     $$
     \|[\rho_{AB} \otimes I_C,\, I_A \otimes \rho_{BC}]\|_F^2 = \frac{2193599683523712662703194112}{135273488950032085957183837890625} > 0.
     $$
3. *(Exact 2D Square-Torus Nearest-Neighbor Closure).* For every $L \ge 4$, the 2D square torus $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$ is **triangle-free** (girth $4$, with $|V| = L^2$, $|E| = 2L^2$, and $0$ triangles). Consequently, every full-rank **exact** quantum Markov state on $\Lambda_L$ ($\mathcal{I}_\rho(A:C|B) = 0$ whenever $d(A, C) \ge 2$) satisfies $\Phi_\rho(X) = 0$ for all $|X| \ge 3$ and all non-adjacent pairs $|X| = 2$, and is therefore an exact nearest-neighbor Gibbs state $\rho = e^{-H}/\operatorname{Tr}(e^{-H})$ with $H = \sum_{x \in \Lambda_L} h_{\{x\}} + \sum_{\langle x,y\rangle} h_{\{x,y\}}$ (strictly $(J, \mu)$-quasilocal with range $1$).

**Proof.**
*(1)* By Hayden–Jozsa–Petz–Winter (2004, Theorem 6), $\mathcal{I}_\rho(A:C|B) = 0$ for full-rank $\rho_{ABC} > 0$ holds iff $\mathcal{H}_B$ decomposes as $\bigoplus_j \mathcal{H}_{B_j^L} \otimes \mathcal{H}_{B_j^R}$ with $\rho_{ABC} = \bigoplus_j p_j \rho_{A B_j^L} \otimes \rho_{B_j^R C}$ ($p_j > 0$, each factor full-rank). On each orthogonal block $j$,
$$
\rho_{AB} = \bigoplus_j p_j \rho_{A B_j^L} \otimes \rho_{B_j^R},\qquad
\rho_{BC} = \bigoplus_j p_j \rho_{B_j^L} \otimes \rho_{B_j^R C},\qquad
\rho_B = \bigoplus_j p_j \rho_{B_j^L} \otimes \rho_{B_j^R}.
$$
Substituting these block decompositions directly into $\mathcal{R}_{B \to BC}^{\mathrm{Petz}}(\rho_{AB})$ cancels $\rho_{B_j^L}^{\pm 1/2}$ on the left and $\rho_{B_j^R}^{\pm 1/2}$ on the right, recovering $\bigoplus_j p_j \rho_{A B_j^L} \otimes \rho_{B_j^R C} = \rho_{ABC}$. Taking blockwise logarithms immediately yields
$$
\log \rho_{ABC} = \bigoplus_j \bigl(\log p_j + \log \rho_{A B_j^L} + \log \rho_{B_j^R C}\bigr) = \log \rho_{AB} + \log \rho_{BC} - \log \rho_B.
$$
Conversely, $\Phi_\rho(ABC) = 0$ implies $\mathcal{I}_\rho(A:C|B) = \operatorname{Tr}[\rho_{ABC} \Phi_\rho(ABC)] = 0$, and Petz recovery $\rho_{ABC} = \mathcal{R}_{B\to BC}^{\mathrm{Petz}}(\rho_{AB})$ implies saturation of data processing for $D(\rho_{ABC} \| \rho_{AB} \otimes \rho_C)$ under $\operatorname{Tr}_C$, hence $\mathcal{I}_\rho(A:C|B) = 0$.

*(2)* Since $40^2 + 36^2 + 48^2 + 27^2 = 5929 = 77^2$, $\operatorname{Tr}(\rho_{AB}) = 1$ and $\rho_{AB} > 0$. Computing the partial trace over $A$ in the computational basis:
$$
\langle 0 | \rho_B | 0 \rangle = \frac{9}{25}\lambda_1 + \frac{16}{25}\lambda_2 + \lambda_4 = \frac{9\cdot 1600 + 16\cdot 1296 + 25\cdot 729}{25 \cdot 5929} = \frac{53361}{148225} = \frac{231^2}{385^2} = \frac{9}{25},
$$
and $\langle 1 | \rho_B | 1 \rangle = 1 - \frac{9}{25} = \frac{16}{25}$, with $\langle 0 | \rho_B | 1 \rangle = 0$. Because $\langle 00 | \rho_{AB} | 11 \rangle = \frac{12}{25}(\lambda_1 - \lambda_2) = \frac{3648}{148225} \neq 0$ and $\mu_1 - \mu_0 = \frac{7}{25} \neq 0$, we have $\langle 00 | [\rho_{AB}, I_A \otimes \rho_B] | 11 \rangle = \frac{25536}{3705625} \neq 0$. All exact matrix equalities (Petz recovery, symbolic $\Phi_\rho(ABC) = 0$ in the $\mathbb{Q}$-basis $\{\log p : p \text{ prime}\}$, $\mathcal{I}_\rho(A:C|B) = 0$, and exact Frobenius commutator norms) are certified in `verify_certificate.py` (**P01–P03**, **N01–N03**).

*(3)* On $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$ with $L \ge 4$, no three vertices can be pairwise at $\ell_1$-distance $1$ because any two neighbors of $(0,0)$ in $\{(\pm 1, 0), (0, \pm 1)\}$ have pairwise $\ell_1$-distance $2$ (since $L \ge 4$ prevents wrap-around distance $1$). Hence $\Lambda_L$ is triangle-free with girth $4$ (**P04**, **N04**). Every clique of $\Lambda_L$ has size $\le 2$ (vertices and edges). By Theorem 2(2) below (or Leifer–Poulin 2008 / Brown–Poulin 2012), $\Phi_\rho(X) = 0$ for every non-clique $X$, leaving only $1$-body and nearest-neighbor $2$-body terms. $\square$

---

## 2. Theorem 2 (Exact Möbius Inversion, 2D Combinatorial Growth, and Toric-Code Topological Obstruction)

**Theorem 2.**
1. *(Exact Möbius Inversion on $\mathcal{P}(\Lambda_L)$).* For any full-rank state $\rho > 0$ on $\Lambda_L$, define for each $X \subseteq \Lambda_L$ the modular Möbius potential
   $$
   \Phi_\rho(X) := -\sum_{Y \subseteq X} (-1)^{|X \setminus Y|} \log \rho_Y \qquad (\log \rho_\emptyset := 0),
   $$
   where $\log \rho_Y$ is understood as $\log \rho_Y \otimes I_{\Lambda_L \setminus Y}$. Then $\Phi_\rho(X)$ is supported on $X$, and
   $$
   -\log \rho = \sum_{X \subseteq \Lambda_L} \Phi_\rho(X)
   $$
   holds identically.
2. *(Exact Non-Adjacent Vanishing in Markov Networks).* Suppose $X \subseteq \Lambda_L$ contains two distinct sites $u, v \in X$ such that for every subset $W \subseteq S := X \setminus \{u, v\}$, $\mathcal{I}_\rho(u : v \mid W) = 0$. Then $\Phi_\rho(X) = 0$ identically.
3. *(2D Super-Exponential Subset Counting & Rank-Deficient Topological Obstruction).*
   - On $\Lambda_L$ ($L > 2r$), the $\ell_1$-ball $B_r(x) := \{y \in \Lambda_L : d_{\Lambda_L}(x, y) \le r\}$ has exact cardinality $|B_r(x)| = 2r^2 + 2r + 1$, so the number of subsets $X \subseteq B_r(x)$ containing $x$ is $2^{2r(r+1)}$ (super-exponential in $r$, compared to $2^{2r}$ in 1D).
   - Full-rankness and **global** (non-contractible) Markov decay are both essential: on the $2\times 2$ periodic toric code (8 edge qubits, 4 vertex stabilizers $A_v$, 4 plaquette stabilizers $B_p$), the stabilizer group has exact $\mathbb{F}_2$-rank $6$ (yielding $2^{8-6} = 4$-fold ground-state degeneracy), and the maximally mixed ground-state projector $\rho_{\mathrm{TC}}$ has exact non-contractible strip CMI
     $$
     \mathcal{I}_{\rho_{\mathrm{TC}}}(A : C \mid B) = 2 \log 2 > 0,
     $$
     even though every contractible annulus tripartition on large tori has $\mathcal{I} = 0$.

**Proof.**
*(1)* Swapping the order of summation in $\sum_{X \subseteq \Lambda_L} \Phi_\rho(X)$ gives
$$
\sum_{X \subseteq \Lambda_L} \Phi_\rho(X) = -\sum_{Y \subseteq \Lambda_L} \left(\sum_{Y \subseteq X \subseteq \Lambda_L} (-1)^{|X \setminus Y|}\right) \log \rho_Y = -\sum_{Y \subseteq \Lambda_L} (1 - 1)^{|\Lambda_L \setminus Y|} \log \rho_Y = -\log \rho_{\Lambda_L}.
$$
Verified identically on $\mathcal{P}(\{1,2,3,4\})$ and on the full-rank thermalized 4-qubit plaquette Gibbs state $\rho = \frac{1}{16}\bigl(I + \frac{3}{5} Z_1 Z_2 Z_3 Z_4\bigr)$ (whose eigenvalues are $\frac{1}{10}$ and $\frac{1}{40}$, with $\Phi_\rho(X) = 0$ for $|X| \in \{2, 3\}$ and $\Phi_\rho(\{1,2,3,4\}) \neq 0$, **P05**, **N05**).

*(2)* Partition all subsets $Y \subseteq X$ into $2^{|S|}$ quadruples $\{W, W \cup \{u\}, W \cup \{v\}, W \cup \{u, v\}\}$ indexed by $W \subseteq S$. Each quadruple contributes
$$
-(-1)^{|S \setminus W|} \bigl(\log \rho_{W \cup \{u,v\}} - \log \rho_{W \cup \{u\}} - \log \rho_{W \cup \{v\}} + \log \rho_W\bigr) = -(-1)^{|S \setminus W|} \Phi_\rho(u : v \mid W) = 0
$$
by Theorem 1(1). Hence $\Phi_\rho(X) = 0$ identically (**P06**).

*(3)* The $\ell_1$-shell at distance $k \ge 1$ on $\mathbb{Z}^2$ has $4k$ points, so $|B_r(x)| = 1 + \sum_{k=1}^r 4k = 2r^2 + 2r + 1$, giving $2^{|B_r(x)| - 1} = 2^{2r(r+1)}$ subsets containing $x$ (**P07**). For the $2\times 2$ toric code, exact $\mathbb{F}_2$ Gaussian elimination certifies $\operatorname{rank}_{\mathbb{F}_2}(\langle A_v, B_p\rangle) = 6$, pairwise symplectic commutation of all stabilizers and logical $Z$-loops $W_{z1}, W_{z2}$, and via the exact stabilizer entropy formula $S(\rho_R) = (|R| - \log_2 |\mathcal{S}_R|) \log 2$ on the non-contractible strip partition $A = \{h(0,0), h(1,0)\}$, $C = \{h(0,1), h(1,1)\}$, $B = \{v(0,0), v(0,1), v(1,0), v(1,1)\}$, we obtain $\mathcal{I}_{\rho_{\mathrm{TC}}}(A:C|B) = 2\log 2 > 0$ (**P08**, **N06**). $\square$

---

## 3. Theorem 3 (Unbounded Spectral-Ratio Blow-Up of the Modular Möbius Defect)

A natural temptation for proving PC-90900 is to truncate the exact Möbius expansion $-\log \rho = \sum_X \Phi_\rho(X)$ directly in operator norm, hoping that small CMI $\mathcal{I}_\rho(A:C|B)$ forces small $\|\Phi_\rho(ABC)\|$. The next theorem proves unconditionally that **no such operator-norm bound exists**, even for classical 3-qubit states.

**Theorem 3.** For every $\eta \in (0, \tfrac{1}{8})$, define the full-rank classical 3-qubit density matrix $\rho(\eta) = \sum_{a,b,c \in \{0,1\}} p_\eta(a,b,c)\,|abc\rangle\langle abc|$ by
$$
p_\eta(a, 1, c) = \frac{1}{8}\quad (a, c \in \{0,1\}),
$$
$$
p_\eta(0,0,0) = \frac{1}{2} - 2\eta - \eta^3,\qquad
p_\eta(1,0,0) = \eta,\qquad
p_\eta(0,0,1) = \eta,\qquad
p_\eta(1,0,1) = \eta^3.
$$
Let $q_\eta(a,b,c) := \frac{p_{AB}(a,b)\,p_{BC}(b,c)}{p_B(b)}$ be its exact 2-local Markov projection. Then:
1. *(Quadratic CMI Decay).* For all $\eta = 2^{-m}$ ($m \ge 4$),
   $$
   \mathcal{I}_{\rho(\eta)}(A : C \mid B) = D(p_\eta \| q_\eta) \le \chi^2(p_\eta \| q_\eta) = 2\eta^2 + O(\eta^3) \le 3\eta^2.
   $$
2. *(Logarithmic Operator-Norm Blow-Up).* The exact 3-body Möbius term $\Phi_{\rho(\eta)}(ABC) = \log \rho_{ABC} - \log \rho_{AB} - \log \rho_{BC} + \log \rho_B$ satisfies
   $$
   \|\Phi_{\rho(\eta)}(ABC)\| \ge \left|\log \frac{p_\eta(1,0,1)\,p_B(0)}{p_{AB}(1,0)\,p_{BC}(0,1)}\right| = \log\!\left(\frac{2(1+\eta^2)^2}{\eta}\right) > \log\!\left(\frac{2}{\eta}\right).
   $$
3. *(Unbounded Spectral-Ratio Divergence).* Setting $\eta = 2^{-m}$ ($m \ge 4$),
   $$
   \frac{\|\Phi_{\rho(2^{-m})}(ABC)\|^2}{\mathcal{I}_{\rho(2^{-m})}(A : C \mid B)} > \frac{\bigl(\tfrac{693}{1000}(m+1)\bigr)^2}{\chi^2(p_{2^{-m}} \| q_{2^{-m}})} > \frac{(m+1)^2 \cdot 4^m}{10} \xrightarrow{m \to \infty} +\infty.
   $$
4. *(Trace-Norm Regularization Rescue).* Despite $\|\Phi_{\rho(\eta)}(ABC)\| \to +\infty$, the exact 2-local Markov state $q_\eta$ ($\mathcal{I}_{q_\eta}(A:C|B) = 0$) satisfies
   $$
   \|\rho(\eta) - q_\eta\|_1 \le 8\eta^2 + 4\eta^3 \xrightarrow{\eta \to 0^+} 0.
   $$

**Proof.**
Direct summation gives $p_B(0) = \frac{1}{2}$, $p_{AB}(1,0) = p_{BC}(0,1) = \eta + \eta^3$, and $p_{AB}(0,0) = p_{BC}(0,0) = \frac{1}{2} - \eta$. For any two positive distributions $p, q$, $\log(p/q) \le p/q - 1$ implies the exact rational bound
$$
D(p \| q) = \sum_x p(x) \log \frac{p(x)}{q(x)} \le \sum_x p(x)\left(\frac{p(x)}{q(x)} - 1\right) = \sum_x \frac{(p(x) - q(x))^2}{q(x)} = \chi^2(p \| q).
$$
Evaluating $p_\eta - q_\eta$ on $b=0$ yields $p_\eta(0,0,0) - q_\eta(0,0,0) = -2\eta^2 - \eta^3$, $p_\eta(1,0,0) - q_\eta(1,0,0) = p_\eta(0,0,1) - q_\eta(0,0,1) = 2\eta^2 - \eta^3 + 2\eta^4$, and $p_\eta(1,0,1) - q_\eta(1,0,1) = -2\eta^2 + \eta^3 - 4\eta^4 - 2\eta^6$, while $p_\eta = q_\eta$ on $b=1$. Since $q_\eta(1,0,1) = 2\eta^2(1+\eta^2)^2$, $\chi^2(p_\eta \| q_\eta) = 2\eta^2 + O(\eta^3) \le 3\eta^2$ for $\eta = 2^{-m}$ ($m \ge 4$). At $(1,0,1)$,
$$
\frac{p_\eta(1,0,1)\,p_B(0)}{p_{AB}(1,0)\,p_{BC}(0,1)} = \frac{\eta^3 \cdot \frac{1}{2}}{(\eta + \eta^3)^2} = \frac{\eta}{2(1+\eta^2)^2} < \frac{\eta}{2},
$$
so $\|\Phi_{\rho(\eta)}(ABC)\| > \log(2/\eta) = (m+1)\log 2$. Using the exact rational series $\log 2 = 2\sum_{k=0}^\infty \frac{1}{(2k+1)3^{2k+1}}$, we certify $\frac{693}{1000} < \log 2 < \frac{694}{1000}$ (**P09**) and verify the strict blow-up for $m \in \{4, 8, 12, 16, 20\}$ (reaching $\|\Phi\|^2 / \mathcal{I} > 1.16 \times 10^{14}$ at $m=20$, falsifying any uniform ratio bound, **P10**, **N07**). Finally, summing $|p_\eta(x) - q_\eta(x)|$ gives $\|\rho(\eta) - q_\eta\|_1 \le 8\eta^2 + 4\eta^3$, while $\chi^2(q_\eta \| q_{\eta,AB} q_{\eta,BC}/q_{\eta,B}) = 0$ (**P11**). $\square$

**Consequence for PC-90900:** Any proof of PC-90900 **cannot** bound $\|H_\rho - H_\rho^{(r)}\|$ directly in operator norm from CMI decay alone; it must regularize small eigenvalues (e.g., $\tilde{\rho} = (1-\delta)\rho + \delta 2^{-L^2} I$) or construct a smoothed Hamiltonian approximating $\rho$ in trace norm / relative entropy.

---

## 4. Theorem 4 (Rotated Petz Recovery Bridge: 1D Tree Telescoping vs. 2D Sequential Recovery Budget)

**Theorem 4.**
1. *(Universal Rotated Petz Recovery; Fawzi–Renner 2015, Sutter–Tomamichel–Harrow 2016, Junge–Renner–Sutter–Wilde–Winter 2018).* For every tripartition $\Lambda_L = A \sqcup B \sqcup C$ and every state $\rho$ on $\mathcal{H}_{\Lambda_L}$, there exists a universal rotated Petz recovery channel $\mathcal{R}_{B \to BC}^{\mathrm{rot}}$ (independent of $A$) such that
   $$
   -2 \log F\bigl(\rho_{ABC},\, \mathcal{R}_{B \to BC}^{\mathrm{rot}}(\rho_{AB})\bigr) \le \mathcal{I}_\rho(A : C \mid B),
   $$
   and hence by Fuchs–van de Graaf ($\frac{1}{2}\|\rho - \sigma\|_1 \le \sqrt{1 - F(\rho,\sigma)^2}$) and $1 - e^{-x} \le x$,
   $$
   \left\|\rho_{ABC} - \mathcal{R}_{B \to BC}^{\mathrm{rot}}(\rho_{AB})\right\|_1 \le 2\sqrt{\mathcal{I}_\rho(A : C \mid B)}.
   $$
2. *(Cell-Product Global Trace-Norm Barrier).* The disjoint cell-product construction $H = \sum_{j=1}^M (-\log \tilde{\rho}_{K_j})$ with cell side $R$ achieves relative-entropy density $D(\rho \| e^{-H}) \le (8 C_0 e^{-1/\xi}/R + \varepsilon/R^2)L^2 < \varepsilon L^2$, but reducing $D(\rho \| e^{-H})$ below the Pinsker threshold $\varepsilon^2/2$ requires
   $$
   R \ge \frac{16 C_0 e^{-1/\xi} L^2}{\varepsilon^2},
   $$
   which exceeds the torus size $L$ whenever $16 C_0 e^{-1/\xi} L > \varepsilon^2$ (for $(C_0, \xi, \varepsilon, L) = (\tfrac{1}{2}, \tfrac{1}{2}, \tfrac{1}{10}, 100)$, $R > 1.08 \times 10^6 \gg L = 100$).
3. *(2D Sequential Petz-Recovery Budget at $O(\log(L/\varepsilon))$ Width).* By contrast, decomposing $\Lambda_L$ into $M = (L/\ell)^2$ overlapping patches of buffer width $\ell$ (each local recovery having boundary $|\partial A_j| \le 4\ell$ and separation $\ell$) yields cumulative rotated-Petz trace-norm error
   $$
   \sum_{j=1}^M 2\sqrt{C_0 \cdot 4\ell \cdot e^{-\ell/\xi}} = \frac{4 L^2}{\ell^{3/2}} \sqrt{C_0}\, e^{-\ell/(2\xi)},
   $$
   which is $\le \varepsilon$ whenever
   $$
   16 C_0 L^4 \le \varepsilon^2 \ell^3 e^{\ell/\xi},
   $$
   satisfied at **logarithmic** width $\ell = O(\xi \log(L/\varepsilon))$ (certified at $(C_0, \xi, \varepsilon, L) = (\tfrac{1}{2}, \tfrac{1}{2}, \tfrac{1}{10}, 100)$ with $\ell = 20$).

**Proof.**
*(1)* Immediate from Junge et al. (2018, Theorem 2.1): $F(\rho_{ABC}, \mathcal{R}_{B\to BC}^{\mathrm{rot}}(\rho_{AB}))^2 \ge e^{-\mathcal{I}_\rho(A:C|B)}$, combined with $\frac{1}{2}\|\rho - \sigma\|_1 \le \sqrt{1 - F^2} \le \sqrt{1 - e^{-\mathcal{I}}} \le \sqrt{\mathcal{I}}$.
*(2)* From $e < \frac{14}{5}$ (certified via the exact factorial series $\sum_{k=0}^9 \frac{1}{k!} + \frac{1}{9\cdot 9!}$), $e^{-2} > \frac{1}{8}$, giving $R_{\min} = 16 C_0 e^{-2} L^2 / \varepsilon^2 > 10^6 \gg 100$ (**P12**, **N08**).
*(3)* Squaring $\frac{4L^2}{\ell^{3/2}}\sqrt{C_0} e^{-\ell/(2\xi)} \le \varepsilon$ gives $16 C_0 L^4 \le \varepsilon^2 \ell^3 e^{\ell/\xi}$. Using $e > \frac{27}{10}$ (exact factorial partial sum), at $\ell = 20$ we have $e^{40} > (27/10)^{40}$, certifying the inequality with vast margin (**P13**). $\square$

**Structural Meaning:** $O(\log(L/\varepsilon))$-width local Petz recovery **already** reconstructs any 2D $(C_0, \xi)$-globally Markov state in global trace norm $\le \varepsilon$ as a composition of $M = (L/\ell)^2$ local quantum channels. The sole gap to PC-90900 is turning this channel composition into a **single quasilocal Gibbs state** $e^{-H}/\operatorname{Tr}(e^{-H})$.

---

## 5. Theorem 5 (Exact 2D Cycle / Bethe–Peierls Partition-Function & Commutator Obstruction)

Why does Kato–Brandão's 1D proof (arXiv:1609.06636, Theorem 1) not immediately extend to 2D? In 1D, the open-chain modular ansatz $H_{\mathrm{tree}} = -\sum_{i=1}^{m-1} \log \rho_{A_i A_{i+1}} + \sum_{i=2}^{m-1} \log \rho_{A_i}$ satisfies $\operatorname{Tr}(e^{-H_{\mathrm{tree}}}) \le 1$ by induction using **Lieb's triple-matrix inequality**, because adding each new block touches only a single boundary (treewidth $1$). On the 2D torus $\Lambda_L$ (treewidth $\Theta(L)$, $L^2$ fundamental $4$-cycles), **both** the partition-function bound $\operatorname{Tr}(e^{-H}) \le 1$ and marginal commutativity fail strictly.

**Theorem 5.**
1. *(Exact 1D Tree vs. 2D 4-Cycle Partition-Function Identity).* For any $\alpha \in (0, \frac{1}{4})$, consider the full-rank pair-correlated distribution on the 4-cycle $C_4$ ($0 - 1 - 2 - 3 - 0$),
   $$
   p_\alpha(s_0, s_1, s_2, s_3) := \frac{1}{16}\bigl(1 + \alpha(s_0 s_1 + s_1 s_2 + s_2 s_3 + s_3 s_0)\bigr),\qquad s_i \in \{-1, +1\}.
   $$
   Every edge marginal is $p_{uv}(s_u, s_v) = \frac{1}{4}(1 + \alpha s_u s_v)$ and every vertex marginal is $p_u(s_u) = \frac{1}{2}$. Define the Kato–Brandão / Bethe–Peierls cyclic modular Hamiltonian
   $$
   H_{\mathrm{cycle}} := -\sum_{e \in C_4} \log p_e + \sum_{v \in C_4} \log p_v,
   $$
   and its 1D open-chain (tree $P_4$) counterpart $H_{\mathrm{tree}} := -\sum_{e \in P_4} \log p_e + \sum_{v \in \{1,2\}} \log p_v$. Then identically:
   $$
   \operatorname{Tr}\!\left(e^{-H_{\mathrm{tree}}}\right) = 1, \qquad\text{whereas}\qquad
   \operatorname{Tr}\!\left(e^{-H_{\mathrm{cycle}}}\right) = 1 + \alpha^4 > 1.
   $$
   In particular, for $\alpha = \frac{1}{5}$, $\operatorname{Tr}(e^{-H_{\mathrm{cycle}}}) = \frac{626}{625} > 1$, and the cyclic relative-entropy identity
   $$
   D\!\left(p_\alpha \,\Big\|\, \frac{e^{-H_{\mathrm{cycle}}}}{\operatorname{Tr}(e^{-H_{\mathrm{cycle}}})}\right) = \operatorname{Tr}(p_\alpha H_{\mathrm{cycle}}) - S(p_\alpha) + \log(1 + \alpha^4)
   $$
   incurs a strictly positive partition-function penalty $\log(1 + \alpha^4) > \frac{\alpha^4}{1 + \alpha^4} = \frac{1}{626} > 0$ per plaquette.
2. *(Non-Commuting 2D Plaquette Overlap).* For overlapping 2-qubit marginals $\rho_{AB}, \rho_{BC}$ built from the exact rational witness of Theorem 1 on a 2D plaquette corner $(A, B, C)$, the modular generators fail to commute:
   $$
   [\log \rho_{AB} \otimes I_C,\, I_A \otimes \log \rho_{BC}] \neq 0
   $$
   (with 6 distinct nonzero prime-logarithm matrix components $(\log p)(\log q)$).

**Proof.**
*(1)* Expanding $\prod_{e \in C_4} (1 + \alpha s_e)$ over $s \in \{-1, +1\}^4$, every term containing an odd power of any $s_v$ sums to $0$. The only surviving monomials are the empty product ($1$) and the full cycle product $\alpha^4 s_0^2 s_1^2 s_2^2 s_3^2 = \alpha^4$, giving $\operatorname{Tr}(e^{-H_{\mathrm{cycle}}}) = 1 + \alpha^4$. On the tree $P_4$, no nonempty subset of edges has even degree at every vertex, so only $1$ survives and $\operatorname{Tr}(e^{-H_{\mathrm{tree}}}) = 1$. The strict lower bound $\log(1+u) > \frac{u}{1+u}$ for $u > 0$ yields $\log(1+\alpha^4) > \frac{\alpha^4}{1+\alpha^4} > 0$. Certified in exact rational arithmetic for $\alpha \in \{\frac{1}{5}, \frac{1}{6}, \frac{1}{10}\}$ (**P14–P15**, **N09–N10**).
*(2)* Direct exact symbolic commutator computation in the $\mathbb{Q}$-basis $\{(\log p)(\log q)\}$ certifies $[\log \rho_{AB} \otimes I_C, I_A \otimes \log \rho_{BC}] \neq 0$ (**P16**, **N11**). $\square$

---

## 6. Theorem 6 (Exact Conditional Reduction Theorem for PC-90900)

We isolate the minimal remaining 2D modular-stitching hypothesis sufficient to resolve PC-90900 affirmatively.

**Hypothesis $(\mathrm{H}_{\mathrm{2D}})$ (2D Regularized Modular Stitching & Partition-Function Control).**  
For every $C_0, \xi, \varepsilon \in (0, 1)$, there exist $\mu > 0$ and constants $A, B > 0$, $a, b \in \mathbb{Z}_{\ge 0}$ (depending only on $(C_0, \xi, \varepsilon)$) such that for every $L \ge 4$ and every full-rank $(C_0, \xi)$-globally Markov state $\rho$ on $\Lambda_L$, letting $\delta := \varepsilon / 4$ and $\tilde{\rho} := (1 - \delta)\rho + \delta\,2^{-L^2} I_{\Lambda_L}$, there exists a Hermitian operator $H = \sum_{X \subseteq \Lambda_L} h_X$ satisfying:
1. *(Quasilocal Patch Norm Decay):* For every $x \in \Lambda_L$, at most $B L^b$ nonzero terms $h_X$ contain $x$, and each obeys $\|h_X\| \le A L^a e^{-2\mu \operatorname{diam}(X)}$;
2. *(Global Relative-Entropy Stitching Bound):*
   $$
   \Delta_{\mathrm{stitch}}(\tilde{\rho}, H) := \operatorname{Tr}(\tilde{\rho} H) - S(\tilde{\rho}) + \log \operatorname{Tr}(e^{-H}) \le \frac{\varepsilon^2}{8}.
   $$

**Theorem 6 (Exact Conditional Reduction).**  
*If Hypothesis $(\mathrm{H}_{\mathrm{2D}})$ holds, then the full PC-90900 conjecture holds unconditionally:* for every $C_0, \xi, \varepsilon \in (0, 1)$, every $L \ge 4$, and every full-rank $(C_0, \xi)$-globally Markov state $\rho$ on $\Lambda_L$, the operator $H$ from $(\mathrm{H}_{\mathrm{2D}})$ is $(p(L), \mu)$-quasilocal with $p(L) := A B L^{a+b}$ and satisfies
$$
\left\|\rho - \frac{e^{-H}}{\operatorname{Tr}(e^{-H})}\right\|_1 \le \varepsilon.
$$

**Proof.**
1. *Quasilocality:* For every site $x \in \Lambda_L$,
   $$
   \sum_{X \ni x} e^{\mu \operatorname{diam}(X)} \|h_X\| \le \sum_{X \ni x,\, h_X \neq 0} A L^a e^{-\mu \operatorname{diam}(X)} \le A B L^{a+b} =: p(L),
   $$
   which is a positive polynomial in $L$ independent of $\rho$ (**P18**).
2. *Regularization error:* Since $\|\rho - 2^{-L^2} I\|_1 \le \|\rho\|_1 + \|2^{-L^2} I\|_1 = 2$,
   $$
   \|\rho - \tilde{\rho}\|_1 = \delta \|\rho - 2^{-L^2} I\|_1 \le 2\delta = \frac{\varepsilon}{2}.
   $$
3. *Pinsker + Triangle Closure:* Let $\sigma := e^{-H}/\operatorname{Tr}(e^{-H})$. By definition of quantum relative entropy,
   $$
   D(\tilde{\rho} \| \sigma) = \operatorname{Tr}\bigl[\tilde{\rho}(\log \tilde{\rho} - \log \sigma)\bigr] = -S(\tilde{\rho}) + \operatorname{Tr}(\tilde{\rho} H) + \log \operatorname{Tr}(e^{-H}) = \Delta_{\mathrm{stitch}}(\tilde{\rho}, H) \le \frac{\varepsilon^2}{8}.
   $$
   By quantum Pinsker's inequality ($\|\tilde{\rho} - \sigma\|_1 \le \sqrt{2 D(\tilde{\rho} \| \sigma)}$), we obtain $\|\tilde{\rho} - \sigma\|_1 \le \sqrt{2 \cdot \varepsilon^2 / 8} = \frac{\varepsilon}{2}$. Finally, by the triangle inequality,
   $$
   \|\rho - \sigma\|_1 \le \|\rho - \tilde{\rho}\|_1 + \|\tilde{\rho} - \sigma\|_1 \le \frac{\varepsilon}{2} + \frac{\varepsilon}{2} = \varepsilon.
   $$
   Certified in exact rational arithmetic (**P17**, **N12**). $\square$

---

## 7. Summary of What Remains Open

The theorems above pinpoint the exact mathematical frontier of PC-90900:
- Exact Markovianity on $\Lambda_L$ already forces range-$1$ Gibbs structure (Theorem 1).
- Naive operator-norm Möbius truncation fails catastrophically even on classical 3-qubit states (Theorem 3), so regularization ($\tilde{\rho}$) is mandatory.
- $O(\log(L/\varepsilon))$-width local rotated-Petz recovery already reconstructs $\rho$ in global trace norm $\le \varepsilon$ as a channel composition (Theorem 4).
- Extending Kato–Brandão's 1D Gibbs proof to 2D is blocked specifically by the **2D cycle partition-function defect** $\operatorname{Tr}(e^{-H_{\mathrm{cycle}}}) > 1$ and **plaquette modular non-commutativity** (Theorem 5).
- Resolving PC-90900 reduces cleanly to either proving $(\mathrm{H}_{\mathrm{2D}})$ (e.g., via 2D quantum belief propagation / Araki–Dyson expansions controlling $\log \operatorname{Tr}(e^{-H})$ across $L^2$ cycles) or constructing a sequence $(L_m, \rho_m)$ of full-rank $(C_0, \xi)$-globally Markov states that violates $(\mathrm{H}_{\mathrm{2D}})$ and all $(p(L), \mu)$-quasilocal Gibbs approximations.
