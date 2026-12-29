# PC-90899: Exact Pauli-Spectrum Theorems, an Explicit-Constant Bounded-Ancilla Bound, a Depth-2 Ancilla-Amplification Example, and a Pauli-Truncation Reformulation of the Quantum LMN Conjecture on QAC^0

**Problem.** PC-90899 ([OpenRSI-Foundation/physics-commons#7735](https://github.com/OpenRSI-Foundation/physics-commons/issues/7735)): *Is the Pauli spectrum of every constant-depth $\mathsf{QAC}^0$ circuit concentrated at polylogarithmic degree? Prove or disprove the quantum LMN conjecture.*

**Scope and status (Revision 2, 2026-12-28).** This note gives exact Pauli-spectrum results for $\mathsf{QAC}^0$ circuits. Theorems 1, 2 and 4 and the exact closed forms of Theorem 5 are proved here, and every exact identity, degree-weight formula and sharp inequality is checked with exact rational arithmetic in `verify_certificate.py` (`21/21` positive checks and `14/14` negative controls). Theorem 3 is **not a new result**: it is an explicit-constant re-derivation of Theorem 18 of Nadimpalli, Parham, Vasconcelos and Yuen [1]. Theorem 5 quantifies exactly, on a depth-$2$ read-once CNF circuit, the failure of gate deletion with ancillae that Joshi, Tal, Vasconcelos and Wright already describe on a depth-$2$ read-once DNF circuit [8, Section 2.4]. Theorem 6 (now called Proposition 6) is a **reformulation** of the quantum LMN conjecture, not a reduction to a new lemma: the best low-degree $L^2$ approximation of an operator is its Pauli truncation. A substantive earlier equivalence, between quantum LMN and Parity lower bounds, is Theorem 1.1 of Gretta, Gupta and Joshi [7]. This is **partial progress**: it proves the depth-$d=1$ case for arbitrary ancilla count $a \ge 0$, and it does not settle quantum LMN for any $d \ge 2$ with $a = \operatorname{poly}(n)$. See `REVISIONS.md` for the point-by-point record of Revision 2.

### Prior work and attribution (added in Revision 2)

- **Theorem 3 (bounded-ancilla bound).** Nadimpalli, Parham, Vasconcelos and Yuen [1, Theorem 18] prove $\mathbf{W}^{>k}[\Phi_{C,\psi}] \le O(s^2 2^{-k^{1/d}}) \cdot 2^a \|\psi\|_F^2$ for depth-$d$, size-$s$ QAC circuits with an $a$-qubit auxiliary state $\psi$. Their proof deletes the wide Toffoli gates (Lemma 23), uses a light-cone argument for the remaining narrow-gate circuit (Lemma 22), and pays a factor $2^a\|\psi\|_F^2$ for the auxiliary state (Proposition 29). Our Theorem 3 follows the same route: Part 1 is the single-gate error, Part 2 is the pure-state ($\|\psi\|_F^2 = 1$) case of the $2^a$ blow-up of [1, Proposition 29], stated for operators, and Part 3 is [1, Theorem 18] with $\psi = |0^a\rangle\langle 0^a|$ and size $s = G$. **What is added** is only the explicit constant: $\mathbf{W}^{>k}[\Phi_{\mathcal{E}}] \le 6\,G^2\, 2^{a - \lfloor (k-1)^{1/d} \rfloor}$ in place of the $O(\cdot)$ of [1]. The Parity correlation bound in Theorem 4(1) is likewise an explicit-constant form of [1, Theorem 33] (informally [1, Theorem 2]).
- **Theorem 5 (depth-2 example).** Joshi, Tal, Vasconcelos and Wright [8, Section 2.4] already explain why deleting high-fan-in gates fails once ancillae are present. Their example is the depth-$2$ read-once DNF circuit for TRIBES with $s+1$ ancillae: the layer-$2$ gate has fan-in $O(n/\log n)$ but is activated with constant probability on a uniformly random input, because the ancillae are biased towards $|0\rangle$ after layer $1$. Our circuit $C_{a,r}$ computes the read-once CNF $\mathrm{AND}_a \circ \mathrm{OR}_r$, which is the same construction up to negating the inputs and the output. **What is added** is the exact Fourier spectrum, total influence, block-weight decomposition and amplification ratio $R(a,r)$ for this family. The same section of [8] proves that every depth-$2$ $\mathsf{QAC}^0$ circuit has total influence $O(\log n)$ regardless of the number of ancillae, so the low-degree concentration of $C_{a,r}$ is also an instance of their theorem.
- **Theorem 6 (now Proposition 6).** Since the Pauli strings are orthonormal for the normalized Hilbert-Schmidt inner product, the best $L^2$ approximation of an operator by operators of Pauli degree $\le D$ is its Pauli truncation, with error exactly $\mathbf{W}^{>D}$. The "approximation property" $\mathsf{AP}(d,c)$ is therefore the quantum LMN conjecture restated with rearranged constants; it does not isolate a weaker or independent lemma. The earlier and substantive equivalence is [7, Theorem 1.1]: quantum LMN, in the parametrisation $\mathrm{QLMN}(\gamma)$ of [7] for the output function $f_C$, holds if and only if $\mathrm{PARITY}_n$ is not computable by QAC circuits of depth $\Theta(d)$ and size of order $\gamma(d,n)$ (up to the factors stated in [7]).

### References

- [1] S. Nadimpalli, N. Parham, F. Vasconcelos, H. Yuen, "On the Pauli Spectrum of $\mathsf{QAC}^0$", STOC 2024, arXiv:2311.09631v4 (https://arxiv.org/abs/2311.09631).
- [2] D. Grier, J. Morris, F. Vasconcelos, "How OpenAI Proved $\mathrm{Parity} \notin \mathsf{QAC}^0$ and the State of Quantum Circuit Complexity", arXiv:2612.13040v1 (https://arxiv.org/abs/2612.13040).
- [3]-[6]: Rosenthal (arXiv:2008.07470), Moore (arXiv:quant-ph/9903046), Tal (ECCC TR14-174), Linial-Mansour-Nisan (J. ACM 1993), as listed in the issue.
- [7] L. Gretta, M. Gupta, M. R. Joshi, "Parity $\notin \mathsf{QAC}^0 \iff \mathsf{QAC}^0$ is Fourier-Concentrated", arXiv:2604.02793v2 (https://arxiv.org/abs/2604.02793); Theorem 1.1 (Equivalence of QLMN and Hardness of Parity) checked in the PDF.
- [8] M. R. Joshi, A. Tal, F. Vasconcelos, J. Wright, "Improved Lower Bounds for QAC$^0$", arXiv:2512.14643v4 (https://arxiv.org/abs/2512.14643); Section 2.4 ("Depth-2 QAC0 Circuits have O(log n) Total Influence") checked in the PDF.
- [1, Theorem 18], [1, Lemmas 22-23], [1, Proposition 29] and [1, Theorem 33] were checked in the PDF of arXiv:2311.09631v4.

---

## 0. Notation and Setup

Let $\mathcal{P}_m = \{I, X, Y, Z\}^{\otimes m}$ denote the $4^m$ Hermitian $m$-qubit Pauli strings, and for $P \in \mathcal{P}_m$ let $|P| := |\{j \in [m] : P_j \neq I\}|$ denote its Pauli degree (weight). For any linear operator $M \in \mathcal{L}((\mathbb{C}^2)^{\otimes m})$:

- **Pauli-Fourier coefficients:** $\widehat{M}(P) := 2^{-m}\operatorname{Tr}(P M)$, so $M = \sum_{P \in \mathcal{P}_m} \widehat{M}(P) P$.
- **Normalized Hilbert-Schmidt (Frobenius) norm:** $\|M\|_{2,\mathrm{norm}} := \big(2^{-m}\|M\|_F^2\big)^{1/2} = \big(\sum_{P \in \mathcal{P}_m} |\widehat{M}(P)|^2\big)^{1/2}$ (Parseval's identity).
- **Degree-$m$ weight and degree-$>k$ tail:**
  $$\mathbf{W}^{=r}[M] := \sum_{P \in \mathcal{P}_m : |P|=r} |\widehat{M}(P)|^2, \qquad \mathbf{W}^{>k}[M] := \sum_{P \in \mathcal{P}_m : |P|>k} |\widehat{M}(P)|^2.$$
- **Total Pauli influence (average degree):** $\mathbf{I}[M] := \sum_{P \in \mathcal{P}_m} |P|\,|\widehat{M}(P)|^2 = \sum_{j=1}^m \mathbf{I}_j[M]$, where $\mathbf{I}_j[M] := \sum_{P : P_j \neq I} |\widehat{M}(P)|^2$.
- **Generalized controlled-$Z$ gate:** For any subset $S \subseteq [N]$ of size $k = |S| \ge 1$, $\mathrm{CZ}_S := I^{\otimes N} - 2 |1^k\rangle\langle 1^k|_S \otimes I_{S^c}$ (writing $\mathrm{CZ}_k$ when $S = [k]$).
- **Depth-$d$ $\mathsf{QAC}^0$ channel and Choi operator:** A depth-$d$ $\mathsf{QAC}^0$ circuit $C$ on $N = n + a$ qubits ($n$ input qubits and $a$ auxiliary qubits initialized in $|0^a\rangle$) is a product of $d$ unitary layers, each a tensor product of single-qubit unitaries and generalized $\mathrm{CZ}$ gates on disjoint subsets of qubits, with $G$ generalized $\mathrm{CZ}$ gates in total. Designating one qubit $\mathrm{out} \in [N]$ as output, the $n$-to-$1$-qubit channel is
  $$\mathcal{E}(\rho) := \operatorname{Tr}_{\mathrm{out}^c}\!\big(C(\rho \otimes |0^a\rangle\langle 0^a|)C^\dagger\big),$$
  with Heisenberg adjoint $\mathcal{E}^\dagger(Q) = \langle 0^a| C^\dagger (Q_{\mathrm{out}} \otimes I_{\mathrm{out}^c}) C |0^a\rangle$ on $n$ qubits, and unnormalized $(n+1)$-qubit Choi operator
  $$\Phi_{\mathcal{E}} := (I^{\otimes n} \otimes \mathcal{E})(|\mathrm{EPR}_n\rangle\langle \mathrm{EPR}_n|), \qquad |\mathrm{EPR}_n\rangle := \sum_{x \in \{0,1\}^n} |x\rangle \otimes |x\rangle.$$

---

## 1. Theorem 1: Exact Pauli-Fourier Spectrum of $\mathrm{CZ}_k$ and Single-Layer Degree Jump

**Theorem 1.** *Let $k \ge 1$ and $P = P_1 \otimes \cdots \otimes P_k \in \mathcal{P}_k$. Let $S := \{j \in [k] : P_j \in \{X, Y\}\}$ with $t := |S|$, let $R := [k] \setminus S$, and let $z := |\{j \in R : P_j = Z\}|$, so $|P| = t + z$.*

1. *(Diagonal case $t = 0$.) If $t = 0$, then $\mathrm{CZ}_k P \mathrm{CZ}_k = P$, so $\mathbf{W}^{=m}[\mathrm{CZ}_k P \mathrm{CZ}_k] = \delta_{m, |P|}$ and $\|\mathrm{CZ}_k P \mathrm{CZ}_k - P\|_{2,\mathrm{norm}}^2 = 0$.*
2. *(Off-diagonal case $t \ge 1$: exact support and coefficients.) If $t \ge 1$, then $\mathrm{CZ}_k P \mathrm{CZ}_k$ is supported on the $2^{k-1}$ Pauli strings of the form $Q_S \otimes Z_T$ where $Q_S \in \{X, Y\}^S$ differs from $P_S$ on an **even** number of coordinates in $S$ and $T \subseteq R$. Specifically:*
   $$\widehat{\mathrm{CZ}_k P \mathrm{CZ}_k}(P) = 1 - 2^{2-k}, \qquad |\widehat{\mathrm{CZ}_k P \mathrm{CZ}_k}(P')|^2 = 2^{4-2k} \quad \text{for all other } 2^{k-1}-1 \text{ strings } P' \text{ in the support.}$$
   *In particular, the exact number of nonzero Pauli coefficients is $1$ for $k \in \{1, 2\}$ and $2^{k-1}$ for all $k \ge 3$, and*
   $$\|\mathrm{CZ}_k P \mathrm{CZ}_k - P\|_{2,\mathrm{norm}}^2 = 2^{3-k}.$$
3. *(Exact degree-$m$ weight distribution and high-degree tail.) For all $k \ge 1$, $t \ge 1$, and $m \in \{0, 1, \dots, k\}$:*
   $$\mathbf{W}^{=m}[\mathrm{CZ}_k P \mathrm{CZ}_k] = \begin{cases} 0 & \text{if } m < t, \\ 2^{t + 3 - 2k}\dbinom{k - t}{m - t} + (1 - 2^{3-k})\,\delta_{m, |P|} & \text{if } t \le m \le k. \end{cases}$$
   *Consequently, for every $m \ge |P|$,*
   $$\mathbf{W}^{>m}[\mathrm{CZ}_k P \mathrm{CZ}_k] = 2^{3-k} \cdot 2^{-(k-t)} \sum_{j = m - t + 1}^{k - t} \binom{k - t}{j} \le 2^{3-k},$$
   *with exact equality $\mathbf{W}^{>1}[\mathrm{CZ}_k(X \otimes I^{k-1})\mathrm{CZ}_k] = 2^{3-k}(1 - 2^{-(k-1)})$ at $t = 1, z = 0, m = 1$.*
4. *(Exact total influence.) For all $k \ge 1$ and $t \ge 1$:*
   $$\mathbf{I}[\mathrm{CZ}_k P \mathrm{CZ}_k] = |P| + 2^{2-k}(k - t - 2z),$$
   *and hence $|\mathbf{I}[\mathrm{CZ}_k P \mathrm{CZ}_k] - |P|| \le (k-1) 2^{2-k}$ (which decays exponentially in $k$ and is maximized at $k = 2$ with jump $+1$).*
5. *(Single-layer maximum degree jump.) Let $L = \bigotimes_{j=1}^r \mathrm{CZ}_{S_j}$ be a layer of pairwise disjoint generalized $\mathrm{CZ}$ gates of maximum arity $k_{\max} := \max_j |S_j|$. For any $P \in \mathcal{P}_N$ of weight $|P| = w$, every Pauli string $P'$ in the support of $L P L$ satisfies $|P'| \le w \, k_{\max}$, so the maximum degree jump is $\Delta \deg \le w(k_{\max} - 1)$, with equality attained whenever $P$ has exactly one $X$ factor in each of $w$ disjoint $\mathrm{CZ}_{k_{\max}}$ gates.*

### Proof of Theorem 1

**Part 1.** If $t = 0$, then $P \in \{I, Z\}^{\otimes k}$ is diagonal in the computational basis and commutes with $\mathrm{CZ}_k = I - 2|1^k\rangle\langle 1^k|$, so $\mathrm{CZ}_k P \mathrm{CZ}_k = P$.

**Part 2.** Suppose $t \ge 1$. Since $P_j \in \{X, Y\}$ has zero diagonal entries for every $j \in S$, we have $\langle 1^k | P | 1^k \rangle = \prod_{j=1}^k \langle 1 | P_j | 1 \rangle = 0$. Therefore,
$$\mathrm{CZ}_k P \mathrm{CZ}_k = (I - 2|1^k\rangle\langle 1^k|) P (I - 2|1^k\rangle\langle 1^k|) = P - 2\big(|1^k\rangle\langle 1^k| P + P |1^k\rangle\langle 1^k|\big).$$
To compute the exact Frobenius deviation, observe that $\operatorname{Tr}(|1^k\rangle\langle 1^k| P^2 |1^k\rangle\langle 1^k|) = \langle 1^k | I | 1^k \rangle = 1$ and $\operatorname{Tr}(|1^k\rangle\langle 1^k| P |1^k\rangle\langle 1^k| P) = |\langle 1^k | P | 1^k \rangle|^2 = 0$. Hence
$$\|\mathrm{CZ}_k P \mathrm{CZ}_k - P\|_F^2 = 4\big(1 + 1 + 0 + 0\big) = 8 \implies \|\mathrm{CZ}_k P \mathrm{CZ}_k - P\|_{2,\mathrm{norm}}^2 = 8 \cdot 2^{-k} = 2^{3-k}.$$
Now expand $|1\rangle\langle 1| = \frac{I - Z}{2}$ on each qubit:
- On each $j \in R$, $P_j \in \{I, Z\}$ commutes with $|1\rangle\langle 1|$ and satisfies $|1\rangle\langle 1| P_j = P_j |1\rangle\langle 1| = (-1)^{\mathbf{1}_{P_j = Z}} \frac{I - Z}{2}$. Thus on $R$,
  $$\bigotimes_{j \in R} |1\rangle\langle 1| P_j = (-1)^z 2^{-(k-t)} \sum_{T \subseteq R} (-1)^{|T|} Z_T.$$
- On each $j \in S$, $P_j \in \{X, Y\}$ anticommutes with $Z$, so
  $$|1\rangle\langle 1| P_j = \frac{P_j - Z P_j}{2}, \qquad P_j |1\rangle\langle 1| = \frac{P_j + Z P_j}{2}.$$
  Note that $Z X = i Y$ and $Z Y = -i X$, so $Z P_j = \pm i \widetilde{P}_j$ where $\widetilde{P}_j \in \{X, Y\} \setminus \{P_j\}$. Expanding the tensor products over $S$ and summing:
  $$\bigotimes_{j \in S} \frac{P_j - Z P_j}{2} + \bigotimes_{j \in S} \frac{P_j + Z P_j}{2} = 2^{-t} \sum_{E \subseteq S} \big((-1)^{|E|} + 1\big) \bigotimes_{j \in E} (Z P_j) \otimes \bigotimes_{j \in S \setminus E} P_j.$$
  Every term with $|E|$ odd vanishes identically, while every term with $|E|$ even doubles to coefficient $2^{1-t}$ times a product of $|E|$ factors of $\pm i$ (which is $\pm 1 \in \mathbb{R}$ since $|E|$ is even). There are exactly $2^{t-1}$ even subsets $E \subseteq S$ (since $t \ge 1$), corresponding bijectively to the $2^{t-1}$ strings $Q_S \in \{X, Y\}^S$ differing from $P_S$ on an even number of positions.

Multiplying the $R$-factor ($2^{k-t}$ terms of magnitude $2^{-(k-t)}$), the $S$-factor ($2^{t-1}$ terms of magnitude $2^{1-t}$), and $-2$, the operator $-2(|1^k\rangle\langle 1^k| P + P |1^k\rangle\langle 1^k|)$ is a sum of exactly $2^{k-t} \cdot 2^{t-1} = 2^{k-1}$ distinct Pauli strings, each with coefficient $\pm 2 \cdot 2^{-(k-t)} \cdot 2^{1-t} = \pm 2^{2-k}$. For $P' = P$ (i.e., $E = \emptyset$ and $T = \{j \in R : P_j = Z\}$), $(-1)^z (-1)^{|T|} = (-1)^{2z} = +1$, so its coefficient in $-2(|1^k\rangle\langle 1^k| P + P |1^k\rangle\langle 1^k|)$ is $-2^{2-k}$. Adding $P$ gives $\widehat{\mathrm{CZ}_k P \mathrm{CZ}_k}(P) = 1 - 2^{2-k}$ (which equals $-1$ at $k=1$ and $0$ at $k=2$, leaving $1$ nonzero term for $k \in \{1, 2\}$ and $2^{k-1}$ nonzero terms for $k \ge 3$), while the remaining $2^{k-1}-1$ strings have squared coefficient $(2^{2-k})^2 = 2^{4-2k}$.

**Part 3.** Every string $Q_S \otimes Z_T$ in the support has degree $m = t + |T| \in \{t, \dots, k\}$. For each $m \in \{t, \dots, k\}$, there are $2^{t-1} \binom{k-t}{m-t}$ such strings. If every string carried weight $2^{4-2k}$, degree $m$ would carry weight $2^{t-1} \binom{k-t}{m-t} 2^{4-2k} = 2^{t+3-2k}\binom{k-t}{m-t}$. Correcting the single string $P' = P$ at degree $m = |P|$ adds $(1 - 2^{2-k})^2 - (2^{2-k})^2 = 1 - 2^{3-k}$, yielding the exact formula. Summing over $m > |P|$ drops the Kronecker delta and gives the binomial tail, which is at most $2^{3-k}$ since $2^{-(k-t)}\sum_{j=0}^{k-t}\binom{k-t}{j} = 1$.

**Part 4.** Using $\sum_{j=0}^{k-t} (t + j) \binom{k-t}{j} 2^{-(k-t)} = t + \frac{k-t}{2} = \frac{k+t}{2}$:
$$\mathbf{I}[\mathrm{CZ}_k P \mathrm{CZ}_k] = 2^{3-k}\frac{k+t}{2} + (1 - 2^{3-k})|P| = |P| + 2^{2-k}(k + t - 2(t + z)) = |P| + 2^{2-k}(k - t - 2z).$$
Since $1 \le t \le k$ and $0 \le z \le k - t$, we have $-(k-1) \le k - t - 2z \le k - 1$, giving $|\mathbf{I}[\mathrm{CZ}_k P \mathrm{CZ}_k] - |P|| \le (k-1)2^{2-k}$.

**Part 5.** Because the gates $\mathrm{CZ}_{S_j}$ act on disjoint subsets, $L P L = \bigotimes_j (\mathrm{CZ}_{S_j} P_{S_j} \mathrm{CZ}_{S_j}) \otimes P_{(\bigcup S_j)^c}$. Each gate touching at least one non-identity factor of $P$ can expand that factor's weight to at most $|S_j| \le k_{\max}$, while gates where $P_{S_j} = I$ act trivially. At most $w$ gates touch the support of $P$, so every $P'$ in the support of $L P L$ has $|P'| \le w k_{\max}$. Equality is achieved when $P$ has $w$ disjoint $X$ factors inside $w$ disjoint $\mathrm{CZ}_{k_{\max}}$ gates (since by Part 3 the top-degree weight per gate is $2^{4-2k_{\max}} > 0$ for $k_{\max} \ge 2$, and $1$ for $k_{\max} = 1$). $\square$

---

## 2. Theorem 2: Exact Choi-Heisenberg Reduction and Full Depth-1 $\mathsf{QAC}^0$ Concentration (Arbitrary Ancillas)

**Theorem 2.**
1. *(Exact Choi-Heisenberg Pauli identity.) For any $n$-to-$1$-qubit quantum channel $\mathcal{E}$, all $P \in \mathcal{P}_n$, and all $Q \in \mathcal{P}_1 = \{I, X, Y, Z\}$:*
   $$\widehat{\Phi_{\mathcal{E}}}(P \otimes Q) = \frac{1}{2}\,\widehat{\mathcal{E}^\dagger(Q)}(P^T),$$
   *where $P^T = (-1)^{n_Y(P)} P$. Consequently, for every integer $k \ge 0$:*
   $$\mathbf{W}^{>k}[\Phi_{\mathcal{E}}] = \frac{1}{4}\sum_{Q \in \{X, Y, Z\}} \mathbf{W}^{>k-1}[\mathcal{E}^\dagger(Q)],$$
   *and in particular $\mathbf{W}^{\le n+1}[\Phi_{\mathcal{E}}] = \frac{1}{4} + \frac{1}{4}\sum_{Q \in \{X,Y,Z\}} \|\mathcal{E}^\dagger(Q)\|_{2,\mathrm{norm}}^2 \le 1$.*
2. *(Exact Depth-1 $\mathsf{QAC}^0$ Pauli spectrum with arbitrary ancillas $a \ge 0$.) Let $C = (\bigotimes_j W_j)(\bigotimes_\ell \mathrm{CZ}_{S_\ell})(\bigotimes_j V_j)$ be any depth-$1$ $\mathsf{QAC}^0$ circuit on $n$ inputs and $a \ge 0$ clean ancillas $|0^a\rangle$, with arbitrary single-qubit unitaries $V_j, W_j \in U(2)$ before and after the $\mathrm{CZ}$ layer. If $\mathrm{out}$ participates in a gate $\mathrm{CZ}_{S_1}$ touching $k_{\mathrm{in}} = |S_1 \cap [n]|$ input qubits and $k_{\mathrm{anc}} = |S_1 \setminus [n]|$ ancilla qubits, let $p_j := |\langle 1 | V_j | 0 \rangle|^2 \in [0, 1]$ for $j \in S_1 \setminus [n]$. Then:*
   - *If $\mathrm{out}$ is an ancilla qubit (Subcase 1a), let $q := \prod_{j \in (S_1 \setminus [n]) \setminus \{\mathrm{out}\}} p_j$ and let $(x, y, z)$ be the Bloch vector of $V_{\mathrm{out}}|0\rangle$. Then for every $k \ge 1$:*
     $$\mathbf{W}^{>k}[\Phi_{\mathcal{E}}] = (x^2 + y^2)\, q^2 \cdot 2^{-2 k_{\mathrm{in}}} \sum_{j = k}^{k_{\mathrm{in}}} \binom{k_{\mathrm{in}}}{j} \le 2^{-k}.$$
   - *If $\mathrm{out}$ is an input qubit (Subcase 1b), let $p_{\mathrm{anc}} := \prod_{j \in S_1 \setminus [n]} p_j$. Then for every $k \ge 2$:*
     $$\mathbf{W}^{>k}[\Phi_{\mathcal{E}}] = 2\, p_{\mathrm{anc}}^2 \cdot 2^{-2(k_{\mathrm{in}} - 1)} \sum_{j = k - 1}^{k_{\mathrm{in}} - 1} \binom{k_{\mathrm{in}} - 1}{j} \le 2^{2-k}.$$
   - *If $\mathrm{out}$ is in no multi-qubit gate, $\mathbf{W}^{>k}[\Phi_{\mathcal{E}}] = 0$ for all $k \ge 2$.*
3. *(Depth-$1$ case of quantum LMN.) For **every** depth-$1$ $\mathsf{QAC}^0$ circuit $C$ on $n \ge 1$ inputs and **arbitrarily many** ancillas $a \ge 0$ (independent of $a$ and $G$), and every $k \in \{0, 1, \dots, n+1\}$:*
   $$\mathbf{W}^{>k}[\Phi_{\mathcal{E}}] \le 2^{2-k}.$$

### Proof of Theorem 2

**Part 1.** By definition, $\Phi_{\mathcal{E}} = \sum_{x, y \in \{0,1\}^n} |x\rangle\langle y| \otimes \mathcal{E}(|x\rangle\langle y|)$. Hence for $P \in \mathcal{P}_n$ and $Q \in \mathcal{P}_1$,
$$\widehat{\Phi_{\mathcal{E}}}(P \otimes Q) = 2^{-(n+1)}\sum_{x,y} \langle y|P|x\rangle \operatorname{Tr}\big(Q\,\mathcal{E}(|x\rangle\langle y|)\big) = 2^{-(n+1)}\sum_{x,y} \langle x|P^T|y\rangle \langle y|\mathcal{E}^\dagger(Q)|x\rangle = 2^{-(n+1)}\operatorname{Tr}(P^T \mathcal{E}^\dagger(Q)) = \frac{1}{2}\,\widehat{\mathcal{E}^\dagger(Q)}(P^T).$$
Since $|P^T| = |P|$ and $\mathcal{E}^\dagger(I) = I^{\otimes n}$ (trace preservation), the $Q = I$ term contributes weight $1/4$ at degree $0$ and $0$ at all degrees $> 0$. For $Q \in \{X, Y, Z\}$, $|P \otimes Q| = |P| + 1$, so $|P \otimes Q| > k \iff |P| > k - 1$. Summing squared magnitudes gives $\mathbf{W}^{>k}[\Phi_{\mathcal{E}}] = \frac{1}{4}\sum_{Q \in \{X,Y,Z\}} \mathbf{W}^{>k-1}[\mathcal{E}^\dagger(Q)]$.

**Part 2.** All gates $\mathrm{CZ}_{S_\ell}$ with $\mathrm{out} \notin S_\ell$ and all final single-qubit unitaries $W_j$ ($j \neq \mathrm{out}$) commute with $Q_{\mathrm{out}} \otimes I_{\mathrm{out}^c}$ and cancel in $C^\dagger (Q_{\mathrm{out}} \otimes I_{\mathrm{out}^c}) C$. Let $Q' := W_{\mathrm{out}}^\dagger Q W_{\mathrm{out}}$. Since $\mathrm{CZ}_{S_1}$ applies $Z_{\mathrm{out}}$ iff all other qubits in $S_1$ are in $|1\rangle$,
$$\mathrm{CZ}_{S_1} (Q'_{\mathrm{out}} \otimes I) \mathrm{CZ}_{S_1} = Q'_{\mathrm{out}} \otimes I + (Z Q' Z - Q')_{\mathrm{out}} \otimes |1^{k-1}\rangle\langle 1^{k-1}|_{S_1 \setminus \{\mathrm{out}\}}.$$
Write the Bloch rotation $W_{\mathrm{out}}^\dagger Q W_{\mathrm{out}} = R_{1,Q} X + R_{2,Q} Y + R_{3,Q} Z$ with $R \in SO(3)$. Then $Z Q' Z - Q' = -2(R_{1,Q} X + R_{2,Q} Y)$. Also note that conjugation by the input single-qubit unitaries $\bigotimes_{j \in [n]} V_j$ preserves Pauli degree $|P|$ and hence preserves $\mathbf{W}^{>m}[\cdot]$.

- *Subcase 1a ($\mathrm{out} \in S_1 \setminus [n]$).* Sandwiching with $|\psi_j\rangle = V_j|0\rangle$ for all $j \in S_1 \setminus [n]$ gives
  $$V_{\mathrm{in}} \mathcal{E}^\dagger(Q) V_{\mathrm{in}}^\dagger = \alpha(Q) I^{\otimes n} + q\,\beta(Q) |1^{k_{\mathrm{in}}}\rangle\langle 1^{k_{\mathrm{in}}}|_{S_{\mathrm{in}}},$$
  where $\beta(Q) = \langle \psi_{\mathrm{out}} | (Z Q' Z - Q') | \psi_{\mathrm{out}} \rangle = -2(R_{1,Q} x + R_{2,Q} y)$. By orthogonality of the rows of $R \in SO(3)$,
  $$\sum_{Q \in \{X, Y, Z\}} \beta(Q)^2 = 4(x^2 + y^2) \le 4.$$
  Expanding $|1^{k_{\mathrm{in}}}\rangle\langle 1^{k_{\mathrm{in}}}| = 2^{-k_{\mathrm{in}}} \sum_{T \subseteq S_{\mathrm{in}}} (-1)^{|T|} Z_T$, for any $k \ge 1$ the degree-$>k-1$ weight (i.e., $|T| \ge k$) is
  $$\mathbf{W}^{>k}[\Phi_{\mathcal{E}}] = \frac{1}{4}\sum_{Q \in \{X,Y,Z\}} q^2 \beta(Q)^2 \cdot 2^{-2 k_{\mathrm{in}}} \sum_{j=k}^{k_{\mathrm{in}}} \binom{k_{\mathrm{in}}}{j} = (x^2+y^2) q^2 \cdot 2^{-2 k_{\mathrm{in}}} \sum_{j=k}^{k_{\mathrm{in}}} \binom{k_{\mathrm{in}}}{j}.$$
  If $k_{\mathrm{in}} < k$, this is $0$; if $k_{\mathrm{in}} \ge k$, then $2^{-2 k_{\mathrm{in}}}\sum_{j=k}^{k_{\mathrm{in}}}\binom{k_{\mathrm{in}}}{j} \le 2^{-k_{\mathrm{in}}} \le 2^{-k}$.

- *Subcase 1b ($\mathrm{out} \in S_1 \cap [n]$).* Sandwiching the $k_{\mathrm{anc}}$ ancillas with $|\psi_j\rangle$ yields
  $$V_{\mathrm{in}} \mathcal{E}^\dagger(Q) V_{\mathrm{in}}^\dagger = Q'_{\mathrm{out}} \otimes I - 2 p_{\mathrm{anc}} (R_{1,Q} X + R_{2,Q} Y)_{\mathrm{out}} \otimes |1^{k_{\mathrm{in}}-1}\rangle\langle 1^{k_{\mathrm{in}}-1}|_{S_{\mathrm{in}} \setminus \{\mathrm{out}\}}.$$
  For $k \ge 2$, the first term has degree $1 \le k-1$ and contributes $0$ to $\mathbf{W}^{>k-1}$. For the second term, $\|R_{1,Q} X + R_{2,Q} Y\|_{2,\mathrm{norm}}^2 = R_{1,Q}^2 + R_{2,Q}^2 = 1 - R_{3,Q}^2$, and summing over $Q \in \{X, Y, Z\}$ gives $\sum_Q (1 - R_{3,Q}^2) = 3 - 1 = 2$ exactly. Expanding $|1^{k_{\mathrm{in}}-1}\rangle\langle 1^{k_{\mathrm{in}}-1}|$ on $S_{\mathrm{in}} \setminus \{\mathrm{out}\}$, every subset $T$ of size $j = |T|$ produces Pauli degree $1 + j > k - 1 \iff j \ge k - 1$, giving
  $$\mathbf{W}^{>k}[\Phi_{\mathcal{E}}] = \frac{1}{4} \cdot 4 p_{\mathrm{anc}}^2 \cdot 2 \cdot 2^{-2(k_{\mathrm{in}}-1)} \sum_{j=k-1}^{k_{\mathrm{in}}-1} \binom{k_{\mathrm{in}}-1}{j} = 2 p_{\mathrm{anc}}^2 \cdot 2^{-2(k_{\mathrm{in}}-1)} \sum_{j=k-1}^{k_{\mathrm{in}}-1} \binom{k_{\mathrm{in}}-1}{j}.$$
  If $k_{\mathrm{in}} < k$, this is $0$; if $k_{\mathrm{in}} \ge k$, it is at most $2 \cdot 2^{-(k_{\mathrm{in}}-1)} \le 2 \cdot 2^{-(k-1)} = 2^{2-k}$.

**Part 3.** For $k \ge 2$, Part 2 gives $\mathbf{W}^{>k}[\Phi_{\mathcal{E}}] \le \max(2^{-k}, 2^{2-k}) = 2^{2-k}$. For $k \in \{0, 1\}$, Part 1 gives $\mathbf{W}^{>k}[\Phi_{\mathcal{E}}] \le \frac{3}{4} < 2 \le 2^{2-k}$. $\square$

---

## 3. Theorem 3: Explicit-Constant Re-derivation of the Bounded-Ancilla Bound of Nadimpalli-Parham-Vasconcelos-Yuen

*Attribution (Revision 2).* The bound in Part 3 is [1, Theorem 18] (proved there by deleting wide gates, [1, Lemma 23], and a light-cone argument, [1, Lemma 22]); Part 2 is the pure-state case of [1, Proposition 29]. We present Theorem 3 only as a self-contained re-derivation with the explicit constant $6$; it is not a new result.

**Theorem 3.** *Let $C$ be any depth-$d$ $\mathsf{QAC}^0$ circuit on $n$ input qubits and $a \ge 0$ clean ancilla qubits with $G$ generalized $\mathrm{CZ}$ gates. For any integer width cutoff $w \ge 1$, let $C_{\le w}$ be obtained by replacing every $\mathrm{CZ}_r$ gate of arity $r > w$ by $I$, and let $G_{>w} \le G$ be the number of replaced gates.*

1. *(Exact single-gate Hilbert-Schmidt error.) For every $r \ge 1$, $\|\mathrm{CZ}_r - I\|_{2,\mathrm{norm}}^2 = 2^{2-r}$.*
2. *(Exact ancilla-projection norm-amplification inequality.) For every operator $M$ on $n + a$ qubits, defining $M_0 := \langle 0^a | M | 0^a \rangle$ on $n$ qubits:*
   $$\|M_0\|_{2,\mathrm{norm}}^2 \le 2^a \,\|M\|_{2,\mathrm{norm}}^2,$$
   *with sharp equality attained by $M = I_n \otimes |0^a\rangle\langle 0^a|$.*
3. *(Explicit-constant form of [1, Theorem 18].) For every $d \ge 1$, $a \ge 0$, $w \ge 1$, and every $k \ge w^d + 1$:*
   $$\mathbf{W}^{>k}[\Phi_{\mathcal{E}}] \le 6\, G_{>w}^2 \cdot 2^{a - w}.$$
   *In particular, setting $w = \lfloor (k-1)^{1/d} \rfloor \ge 1$ yields, for every $k \in \{2, \dots, n+1\}$:*
   $$\mathbf{W}^{>k}[\Phi_{\mathcal{E}}] \le 6\, G^2 \cdot 2^{a - \lfloor (k-1)^{1/d} \rfloor}.$$
   *(For $k = 1$, $\mathbf{W}^{>1}[\Phi_{\mathcal{E}}] \le \frac{3}{4}$ always holds; note that $w = 0$ is excluded because even a $0$-gate circuit has light-cone size $1 > 0^d$.)*

### Proof of Theorem 3

**Part 1.** $\mathrm{CZ}_r - I = -2|1^r\rangle\langle 1^r|$ has Frobenius norm $2$, so $\|\mathrm{CZ}_r - I\|_{2,\mathrm{norm}}^2 = 4 \cdot 2^{-r} = 2^{2-r}$, and tensoring with $I_{N-r}$ preserves normalized Frobenius norm.

**Part 2.** Expanding $\|M\|_F^2$ in the computational basis $\{|y\rangle\}_{y \in \{0,1\}^a}$ of the ancilla register:
$$\|M\|_F^2 = \sum_{y, z \in \{0,1\}^a} \|\langle y | M | z \rangle\|_F^2 \ge \|\langle 0^a | M | 0^a \rangle\|_F^2 = \|M_0\|_F^2.$$
Dividing both sides by $2^n$ gives $\|M_0\|_{2,\mathrm{norm}}^2 \le 2^a \cdot 2^{-(n+a)} \|M\|_F^2 = 2^a \|M\|_{2,\mathrm{norm}}^2$. For $M = I_n \otimes |0^a\rangle\langle 0^a|$, $M_0 = I_n$ has $\|M_0\|_{2,\mathrm{norm}}^2 = 1$ while $\|M\|_{2,\mathrm{norm}}^2 = 2^{-a}$, attaining equality.

**Part 3.** Let $U = C$ and $V = C_{\le w}$. Telescoping the $G_{>w}$ gate replacements and using unitary invariance of $\|\cdot\|_F$:
$$\|U - V\|_{2,\mathrm{norm}} \le \sum_{j : r_j > w} \|\mathrm{CZ}_{r_j} - I\|_{2,\mathrm{norm}} = \sum_{j : r_j > w} 2 \cdot 2^{-r_j/2} \le 2\, G_{>w} \cdot 2^{-(w+1)/2}.$$
For any $Q \in \{X, Y, Z\}$ (which satisfies $\|Q\|_{\mathrm{op}} = 1$), let $D_Q := U^\dagger (Q_{\mathrm{out}} \otimes I) U - V^\dagger (Q_{\mathrm{out}} \otimes I) V = (U^\dagger - V^\dagger)(Q_{\mathrm{out}} \otimes I)U + V^\dagger(Q_{\mathrm{out}} \otimes I)(U - V)$. Since $\|A B\|_F \le \|A\|_{\mathrm{op}} \|B\|_F$,
$$\|D_Q\|_{2,\mathrm{norm}} \le 2\,\|U - V\|_{2,\mathrm{norm}} \le 4\, G_{>w} \cdot 2^{-(w+1)/2}.$$
By Part 2, $\|\mathcal{E}^\dagger(Q) - \mathcal{E}_{\le w}^\dagger(Q)\|_{2,\mathrm{norm}}^2 = \|\langle 0^a | D_Q | 0^a \rangle\|_{2,\mathrm{norm}}^2 \le 2^a \|D_Q\|_{2,\mathrm{norm}}^2 \le 16\, G_{>w}^2 \cdot 2^{a - w - 1} = 8\, G_{>w}^2 \cdot 2^{a - w}$.

Now, because $V = C_{\le w}$ has depth $d$ and every gate has arity at most $w \ge 1$, the causal light-cone of the single qubit $\mathrm{out}$ has size at most $w^d$: starting from the weight-$1$ operator $Q_{\mathrm{out}}$, each layer of disjoint gates of arity $\le w$ multiplies the support size by at most $w$ (Theorem 1, Part 5). Projecting the ancillas onto $|0^a\rangle\langle 0^a|$ can only preserve or decrease Pauli degree on the $n$ input qubits, so $\mathbf{W}^{>w^d}[\mathcal{E}_{\le w}^\dagger(Q)] = 0$. By orthogonality of the Pauli basis, for every $k \ge w^d + 1$ (so $k - 1 \ge w^d$):
$$\mathbf{W}^{>k-1}[\mathcal{E}^\dagger(Q)] \le \mathbf{W}^{>w^d}[\mathcal{E}^\dagger(Q)] = \mathbf{W}^{>w^d}[\mathcal{E}^\dagger(Q) - \mathcal{E}_{\le w}^\dagger(Q)] \le \|\mathcal{E}^\dagger(Q) - \mathcal{E}_{\le w}^\dagger(Q)\|_{2,\mathrm{norm}}^2 \le 8\, G_{>w}^2 \cdot 2^{a - w}.$$
Summing over $Q \in \{X, Y, Z\}$ via Theorem 2, Part 1 yields
$$\mathbf{W}^{>k}[\Phi_{\mathcal{E}}] = \frac{1}{4}\sum_{Q \in \{X,Y,Z\}} \mathbf{W}^{>k-1}[\mathcal{E}^\dagger(Q)] \le \frac{3}{4} \cdot 8\, G_{>w}^2 \cdot 2^{a - w} = 6\, G_{>w}^2 \cdot 2^{a - w}. \qquad \square$$

---

## 4. Theorem 4: Exact Parity & GHZ/Cat-State Obstructions and Pauli Influence / Noise-Stability Inequalities

**Theorem 4.**
1. *(Exact Parity obstruction and LMN consequence.) Let $f_C(x) = \langle x | \mathcal{E}^\dagger(Z) | x \rangle$ be the randomized Boolean function of $\mathcal{E}$, and let $\varepsilon := 2^{-n}\sum_{x \in \{0,1\}^n} f_C(x)(-1)^{\sum_{i=1}^n x_i} = \widehat{f_C}([n])$ be its correlation with $\mathrm{Parity}_n$. Then:*
   $$\mathbf{W}^{>n}[\Phi_{\mathcal{E}}] = \mathbf{W}^{=n+1}[\Phi_{\mathcal{E}}] \ge |\widehat{\Phi_{\mathcal{E}}}(Z^{\otimes n} \otimes Z)|^2 = \frac{\varepsilon^2}{4}.$$
   *Consequently:*
   - *(Bounded-ancilla Parity correlation bound; an explicit-constant form of [1, Theorem 33].) By Theorem 3, every depth-$d$ $\mathsf{QAC}^0$ circuit with $G$ gates and $a$ ancillas satisfies*
     $$|\varepsilon| \le 2\sqrt{6}\, G \cdot 2^{(a - \lfloor (n-1)^{1/d} \rfloor)/2} \qquad (n \ge 2).$$
   - *(Conditional $\exp(\Omega_d(n^{1/d}))$ Parity size lower bound.) If the quantum LMN conjecture holds ($\mathbf{W}^{>k}[\Phi_{\mathcal{E}}] \le K(G+1)^\alpha 2^{-\beta k^{1/d}}$), then any depth-$d$ $\mathsf{QAC}^0$ circuit achieving Parity correlation $|\varepsilon| > 0$ must have $G + 1 \ge \big(\frac{\varepsilon^2}{4K}\big)^{1/\alpha} 2^{(\beta/\alpha) n^{1/d}}$.*
2. *(Exact GHZ/Cat-state weight-$n$ identity and fidelity lower bound.) Let $|\mathrm{GHZ}_n\rangle = \frac{1}{\sqrt{2}}(|0^n\rangle + |1^n\rangle)$ for $n \ge 1$.*
   - *For the pure state $|\mathrm{GHZ}_n\rangle\langle \mathrm{GHZ}_n|$, its exact degree-$n$ Pauli weight satisfies*
     $$2^n \,\mathbf{W}^{=n}[|\mathrm{GHZ}_n\rangle\langle \mathrm{GHZ}_n|] = \frac{1}{2} + \frac{\mathbf{1}_{n\text{ even}}}{2^n}.$$
   - *For any $n$-qubit mixed state $\rho$ with fidelity $F := \langle \mathrm{GHZ}_n | \rho | \mathrm{GHZ}_n \rangle \ge \frac{1}{2}$:*
     $$2^n\,\mathbf{W}^{=n}[\rho] \ge \frac{(2F - 1)^2}{2},$$
     *which is sharp for all odd $n$ at $F = 1$.*
3. *(Exact Pauli Markov and depolarizing noise-stability tail bounds.) For any $m$-qubit operator $M$, any integer $k \ge 0$, and any $\rho \in [0, 1)$, defining the depolarizing noise stability $\mathbf{Stab}_\rho[M] := \sum_{P \in \mathcal{P}_m} \rho^{|P|} |\widehat{M}(P)|^2$:*
   $$\mathbf{W}^{>k}[M] \le \frac{\mathbf{I}[M]}{k + 1}, \qquad \mathbf{W}^{>k}[M] \le \frac{\mathbf{W}^{\le m}[M] - \mathbf{Stab}_\rho[M]}{1 - \rho^{k+1}}.$$

### Proof of Theorem 4

**Part 1.** Since $Z^{\otimes n}$ is symmetric and $|Z^{\otimes n} \otimes Z| = n + 1$, Theorem 2 Part 1 gives $\widehat{\Phi_{\mathcal{E}}}(Z^{\otimes n} \otimes Z) = \frac{1}{2}\widehat{\mathcal{E}^\dagger(Z)}(Z^{\otimes n}) = \frac{1}{2}\widehat{f_C}([n]) = \frac{\varepsilon}{2}$. Thus $\mathbf{W}^{>n}[\Phi_{\mathcal{E}}] \ge |\widehat{\Phi_{\mathcal{E}}}(Z^{\otimes n} \otimes Z)|^2 = \varepsilon^2/4$. Applying Theorem 3 at $k = n$ (for $n \ge 2$) gives $\varepsilon^2/4 \le 6 G^2 \cdot 2^{a - \lfloor (n-1)^{1/d}\rfloor}$, i.e., $|\varepsilon| \le 2\sqrt{6}\, G \cdot 2^{(a - \lfloor (n-1)^{1/d}\rfloor)/2}$. Under the quantum LMN conjecture at $k = n$, $\varepsilon^2/4 \le K(G+1)^\alpha 2^{-\beta n^{1/d}}$, which rearranges directly to the stated gate lower bound.

**Part 2.** Write $|\mathrm{GHZ}_n\rangle\langle \mathrm{GHZ}_n| = \frac{1}{2}(|0^n\rangle\langle 0^n| + |1^n\rangle\langle 1^n|) + \frac{1}{2}(|0^n\rangle\langle 1^n| + |1^n\rangle\langle 0^n|)$. The diagonal part expands as $2^{-n}\sum_{S \subseteq [n] : |S|\text{ even}} Z_S$, contributing $Z^{\otimes n}$ (weight $n$) iff $n$ is even (with squared coefficient $2^{-2n}$). The off-diagonal part $O_{\mathrm{GHZ}} := |0^n\rangle\langle 1^n| + |1^n\rangle\langle 0^n|$ expands over the $2^{n-1}$ Pauli strings $\mathcal{S}_{\mathrm{GHZ}}^{(X/Y)} := \{P \in \{X, Y\}^{\otimes n} : n_Y(P) \text{ even}\}$ (all of exact degree $n$), as $O_{\mathrm{GHZ}} = 2^{-(n-1)}\sum_{P \in \mathcal{S}_{\mathrm{GHZ}}^{(X/Y)}} (-1)^{n_Y(P)/2} P$. Each such string has $|\widehat{\rho_{\mathrm{GHZ}}}(P)|^2 = 2^{-2n}$, giving total scaled weight $2^n(2^{n-1} \cdot 2^{-2n} + \mathbf{1}_{n\text{ even}} \cdot 2^{-2n}) = \frac{1}{2} + \frac{\mathbf{1}_{n\text{ even}}}{2^n}$.

For any density matrix $\rho$, $F = \frac{1}{2}(\rho_{0^n,0^n} + \rho_{1^n,1^n} + \operatorname{Tr}(O_{\mathrm{GHZ}}\rho)) \le \frac{1}{2}(1 + \operatorname{Tr}(O_{\mathrm{GHZ}}\rho))$, so $\operatorname{Tr}(O_{\mathrm{GHZ}}\rho) \ge 2F - 1 \ge 0$ when $F \ge 1/2$. Writing $\operatorname{Tr}(O_{\mathrm{GHZ}}\rho) = 2\sum_{P \in \mathcal{S}_{\mathrm{GHZ}}^{(X/Y)}} (-1)^{n_Y(P)/2} \widehat{\rho}(P)$ and applying Cauchy-Schwarz over the $2^{n-1}$ terms:
$$(2F - 1)^2 \le \big(\operatorname{Tr}(O_{\mathrm{GHZ}}\rho)\big)^2 \le 4 \cdot 2^{n-1} \sum_{P \in \mathcal{S}_{\mathrm{GHZ}}^{(X/Y)}} |\widehat{\rho}(P)|^2 \le 2^{n+1} \mathbf{W}^{=n}[\rho],$$
which divides by $2$ to give $2^n \mathbf{W}^{=n}[\rho] \ge (2F - 1)^2 / 2$.

**Part 3.** Every $P$ with $|P| > k$ satisfies $|P| \ge k + 1$ and $1 - \rho^{|P|} \ge 1 - \rho^{k+1} > 0$, so:
$$(k+1)\mathbf{W}^{>k}[M] \le \sum_{|P| > k} |P|\,|\widehat{M}(P)|^2 \le \mathbf{I}[M], \qquad (1 - \rho^{k+1})\mathbf{W}^{>k}[M] \le \sum_{P \in \mathcal{P}_m} (1 - \rho^{|P|})|\widehat{M}(P)|^2 = \mathbf{W}^{\le m}[M] - \mathbf{Stab}_\rho[M]. \qquad \square$$

---

## 5. Theorem 5: Exact Depth-2 Clean-Ancilla Spectrum for $\mathrm{AND}_a \circ \mathrm{OR}_r$ and an Exact Quantification of the Known Failure of Gate Deletion with Ancillae

*Attribution (Revision 2).* Joshi, Tal, Vasconcelos and Wright [8, Section 2.4] already describe why gate deletion fails with ancillae, on the depth-$2$ read-once DNF (TRIBES) circuit: its layer-$2$ gate has large fan-in but is activated with constant probability. $C_{a,r}$ below is the read-once CNF version of the same construction ($\mathrm{AND}_a \circ \mathrm{OR}_r(x) = 1 - \mathrm{OR}_a \circ \mathrm{AND}_r(\bar{x})$). Theorem 5 adds exact closed forms for this family; the phenomenon itself is not new. The low-degree concentration in Part 2 is also implied, up to constants, by the depth-$2$ total-influence bound of [8, Section 2.4].

**Theorem 5.** *For integers $a \ge 1$ and $r \ge 1$, let $n = a r$ and consider the depth-$2$ $\mathsf{QAC}^0$ circuit $C_{a,r}$ on $n$ input qubits, $a$ clean ancillas $|0^a\rangle$, and $1$ clean output qubit $\mathrm{out}$ initialized in $|0\rangle$:*
- *Layer 1 applies $a$ disjoint $\mathrm{TOF}_{r+1}$ gates (each equivalent to $\mathrm{CZ}_{r+1}$ up to single-qubit $X$ and $H$ gates), writing $u_j(x) = \mathrm{OR}_r(x^{(j)}) \in \{0, 1\}$ into the $j$-th ancilla ($j = 1, \dots, a$).*
- *Layer 2 applies a single $\mathrm{TOF}_{a+1}$ gate ($H_{\mathrm{out}} \mathrm{CZ}_{a+1} H_{\mathrm{out}}$) with the $a$ ancillas as controls and $\mathrm{out}$ as target, outputting $g(x) = \mathrm{AND}_a(u_1(x), \dots, u_a(x))$.*

*Let $\mathcal{E}_{a,r}$ be the resulting $n$-to-$1$-qubit channel, and let $f_{a,r}(x) := (-1)^{g(x)} = 1 - 2 g(x)$.*

1. *(Exact Choi-Pauli spectrum.) $\mathcal{E}_{a,r}^\dagger(X) = \mathcal{E}_{a,r}^\dagger(Y) = 0$ identically, $\mathcal{E}_{a,r}^\dagger(Z) = \operatorname{diag}(f_{a,r})$, and hence $\mathbf{W}^{>k}[\Phi_{\mathcal{E}_{a,r}}] = \frac{1}{4}\mathbf{W}^{>k-1}[f_{a,r}]$ for all $k \ge 1$. For every subset $S = S_1 \sqcup \cdots \sqcup S_a \subseteq [a r]$ with $S_j \subseteq [r]$,*
   $$\widehat{f}_{a,r}(S) = \delta_{S, \emptyset} - 2\prod_{j=1}^a c_r(|S_j|), \qquad c_r(0) := 1 - 2^{-r}, \quad c_r(s) := -2^{-r} \; (s \ge 1).$$
2. *(Exact total influence and block-weight decomposition.)*
   $$\mathbf{I}[f_{a,r}] = a r \cdot 2^{-(r-1)} (1 - 2^{-r})^{a-1}, \qquad \sum_{S : \mathrm{blocks}(S) = b} |\widehat{f}_{a,r}(S)|^2 = 4\binom{a}{b}(1 - 2^{-r})^{2a - b} 2^{-r b} \quad (1 \le b \le a).$$
   *In particular, for every $k \ge 1$, every subset $S$ contributing to $\mathbf{W}^{>k}[\Phi_{\mathcal{E}_{a,r}}] = \frac{1}{4}\mathbf{W}^{>k-1}[f_{a,r}]$ has $|S| \ge k$ and hence touches at least $b_{\min} = \lceil k/r \rceil$ blocks, so*
   $\mathbf{W}^{>k}[\Phi_{\mathcal{E}_{a,r}}] \le \sum_{b = \lceil k/r \rceil}^{a} \binom{a}{b}(1 - 2^{-r})^{2a - b} 2^{-r b}.$
3. *(Exact size of the gate-deletion error.) Let $C_{a,r}^{\mathrm{trunc}}$ be obtained by replacing the layer-$2$ $\mathrm{CZ}_{a+1}$ gate by $I$. Then:*
   - *Full-space normalized Hilbert-Schmidt error of the dropped gate:* $\|\mathrm{CZ}_{a+1} - I\|_{2,\mathrm{norm}}^2 = 2^{1 - a}$.
   - *Actual clean-ancilla channel error:* $\|\mathcal{E}_{a,r}^\dagger(Z) - \mathcal{E}_{a,r}^{\mathrm{trunc}\,\dagger}(Z)\|_{2,\mathrm{norm}}^2 = 4(1 - 2^{-r})^a$.
   - *Exact amplification ratio:*
     $$R(a, r) := \frac{\|\mathcal{E}_{a,r}^\dagger(Z) - \mathcal{E}_{a,r}^{\mathrm{trunc}\,\dagger}(Z)\|_{2,\mathrm{norm}}^2}{\|\mathrm{CZ}_{a+1} - I\|_{2,\mathrm{norm}}^2} = 2^{a + 1} (1 - 2^{-r})^a.$$
   *At the balanced threshold $a = 2^r$ ($r \ge 2$), $R(2^r, r) > 2^{a - 1}$ and the clean-ancilla error stays $\ge 1 = \Theta(1)$ while the full-space $L^2$ error is $2^{1-a}$ — yet the actual Pauli spectrum of $\Phi_{\mathcal{E}_{a,r}}$ remains exponentially concentrated above degree $O(r \log a)$.*

### Proof of Theorem 5

**Part 1.** On computational basis input $|x\rangle|0^a\rangle|0\rangle$, $C_{a,r}|x\rangle|0^a\rangle|0\rangle = |x\rangle|\vec{u}(x)\rangle|g(x)\rangle$. Tracing out all $n$ input qubits and $a$ ancillas gives $\mathcal{E}_{a,r}(|x\rangle\langle y|) = \delta_{x,y}|g(x)\rangle\langle g(x)|$. Thus $\mathcal{E}_{a,r}^\dagger(X) = \mathcal{E}_{a,r}^\dagger(Y) = 0$ and $\mathcal{E}_{a,r}^\dagger(Z) = \sum_x (-1)^{g(x)}|x\rangle\langle x| = \operatorname{diag}(f_{a,r})$. On each block $j$, $\mathrm{OR}_r(x^{(j)}) = 1 - \mathbf{1}_{x^{(j)} = 0^r} = 1 - 2^{-r}\sum_{T \subseteq [r]} \chi_T(x^{(j)}) = (1 - 2^{-r})\chi_\emptyset - 2^{-r}\sum_{T \neq \emptyset} \chi_T(x^{(j)})$. Since the blocks act on disjoint variables, multiplying over $j = 1, \dots, a$ gives $g(x) = \sum_S (\prod_{j=1}^a c_r(|S_j|)) \chi_S(x)$, and $f_{a,r} = 1 - 2g$ yields the exact Fourier coefficients.

**Part 2.** A coordinate $(j, i)$ is pivotal for $g$ iff all other $a-1$ blocks evaluate to $1$ (probability $(1 - 2^{-r})^{a-1}$) and the remaining $r-1$ bits in block $j$ are all $0$ (probability $2^{-(r-1)}$). Summing over all $a r$ coordinates gives $\mathbf{I}[f_{a,r}] = a r \cdot 2^{-(r-1)}(1 - 2^{-r})^{a-1}$. For the block decomposition, there are $\binom{a}{b}(2^r - 1)^b$ subsets $S$ touching exactly $b$ blocks, each with $|\widehat{f}_{a,r}(S)|^2 = 4(1 - 2^{-r})^{2(a-b)} 2^{-2rb}$; since $(2^r - 1)2^{-r} = 1 - 2^{-r}$, their sum is $4\binom{a}{b}(1 - 2^{-r})^{2a - b} 2^{-rb}$. Every subset $S$ with $|S| > k - 1$ (i.e., $|S| \ge k$) touches at least $\lceil k/r \rceil$ blocks, yielding $\mathbf{W}^{>k}[\Phi_{\mathcal{E}_{a,r}}] = \frac{1}{4}\mathbf{W}^{>k-1}[f_{a,r}] \le \sum_{b = \lceil k/r \rceil}^{a} \binom{a}{b}(1 - 2^{-r})^{2a-b} 2^{-rb}$.

**Part 3.** Dropping $\mathrm{CZ}_{a+1}$ sets the output to $|0\rangle$ identically, so $\mathcal{E}_{a,r}^{\mathrm{trunc}\,\dagger}(Z) = I^{\otimes n}$ ($\equiv 1$), giving $\|\mathcal{E}_{a,r}^\dagger(Z) - I\|_{2,\mathrm{norm}}^2 = 2^{-n}\sum_x (f_{a,r}(x) - 1)^2 = 4 \Pr_x[g(x) = 1] = 4(1 - 2^{-r})^a$. Dividing by $\|\mathrm{CZ}_{a+1} - I\|_{2,\mathrm{norm}}^2 = 2^{2-(a+1)} = 2^{1-a}$ yields $R(a,r) = 2^{a+1}(1 - 2^{-r})^a$. For $r \ge 2$ and $a = 2^r$, $(1 - 2^{-r})^{2^r} \ge (1 - 1/4)^4 = 81/256 > 1/4$, so $4(1 - 2^{-r})^a > 1$ and $R(2^r, r) > 2^{a-1}$. $\square$

---

## 6. Proposition 6 (formerly Theorem 6): Pauli-Truncation Reformulation of Quantum LMN

*Status (Revision 2).* Revision 1 called this an "Exact Conditional Reduction Theorem" isolating a minimal lemma. That description is withdrawn. Because the Pauli basis is orthonormal, the best $L^2$ approximation by operators of degree $\le D$ is the Pauli truncation, whose error is exactly $\mathbf{W}^{>D}$; so $\mathsf{AP}(d,c)$ below is the quantum LMN conjecture itself with rearranged constants. The statement is kept only as a bookkeeping lemma (it records the factor $4$ and the $w \mapsto c_1 w^d$ change of variables). For a substantive equivalence, between quantum LMN and lower bounds for Parity, see Gretta, Gupta and Joshi [7, Theorem 1.1].

**Proposition 6 (Pauli-truncation reformulation).** *Fix constant depth $d \ge 1$ and polynomial ancilla exponent $c \ge 1$. Consider the following **Clean-Ancilla Low-Degree Operator Approximation Property $\mathsf{AP}(d, c)$**:*

> *There exist constants $K_0, \alpha_0, \beta_0, c_1 > 0$ such that for every $n \ge 1$, every depth-$d$ $\mathsf{QAC}^0$ circuit $C$ on $n$ input qubits and $a \le n^c$ clean ancillas $|0^a\rangle$ with $G$ generalized $\mathrm{CZ}$ gates, every cutoff $w \ge 1$, and every $Q \in \{X, Y, Z\}$, there exists a linear operator $M_Q^{(w)}$ on $n$ qubits supported exclusively on Pauli strings of degree $\le c_1 w^d$ (not required to be implemented by a unitary circuit) satisfying*
> $$\|\mathcal{E}^\dagger(Q) - M_Q^{(w)}\|_{2,\mathrm{norm}}^2 \le K_0 (G + 1)^{\alpha_0} 2^{-\beta_0 w}.$$

*Then $\mathsf{AP}(d, c)$ is equivalent, by Pauli truncation, to the quantum LMN conjecture of PC-90899 (at depth $d$ and ancilla bound $a \le n^c$):*

1. *($\mathsf{AP}(d, c) \implies$ Quantum LMN.) If $\mathsf{AP}(d, c)$ holds with constants $(K_0, \alpha_0, \beta_0, c_1)$, then for every $k \in \{1, \dots, n+1\}$,*
   $$\mathbf{W}^{>k}[\Phi_{\mathcal{E}}] \le \frac{3}{4} K_0 (G + 1)^{\alpha_0} \, 2^{-\beta_0 \lfloor ((k-1)/c_1)^{1/d} \rfloor} \quad (\text{for } k \ge c_1 + 1),$$
   *giving $\mathbf{W}^{>k}[\Phi_{\mathcal{E}}] \le K (G + 1)^{\alpha_0} 2^{-\beta k^{1/d}}$ for all $k \in \{0, \dots, n+1\}$ with $\beta = \beta_0 / (2 c_1^{1/d})$ and $K = \max(1, \frac{3}{4} K_0) \cdot 2^{\beta_0 + \beta c_1^{1/d}}$.*
2. *(Quantum LMN $\implies \mathsf{AP}(d, c)$.) Conversely, if $\mathbf{W}^{>k}[\Phi_{\mathcal{E}}] \le K (G + 1)^\alpha 2^{-\beta k^{1/d}}$ holds for all $k \in \{0, \dots, n+1\}$, then $\mathsf{AP}(d, c)$ holds with $c_1 = 1$, $K_0 = 4K$, $\alpha_0 = \alpha$, $\beta_0 = \beta$, witnessed by the exact Pauli truncation $M_Q^{(w)} := \sum_{|P| \le w^d} \widehat{\mathcal{E}^\dagger(Q)}(P) P$.*

### Proof of Proposition 6

**(Optimality of Pauli truncation.)** For any operator $N$ of Pauli degree $\le D$, write $T_D M := \sum_{|P| \le D}\widehat{M}(P)P$. Then $M - T_D M$ and $T_D M - N$ have disjoint Pauli supports, so $\|M - N\|_{2,\mathrm{norm}}^2 = \mathbf{W}^{>D}[M] + \|T_D M - N\|_{2,\mathrm{norm}}^2 \ge \mathbf{W}^{>D}[M]$, with equality only at $N = T_D M$ (checked exactly in `POS-19` and `NEG-13`). The two directions below are this fact with constants tracked.

**($\Rightarrow$)** For any $k \ge c_1 + 1$, let $w := \lfloor ((k-1)/c_1)^{1/d} \rfloor \ge 1$, so $c_1 w^d \le k - 1$. Since $M_Q^{(w)}$ has zero Pauli weight above degree $c_1 w^d$, orthogonality of the Pauli basis gives
$$\mathbf{W}^{>k-1}[\mathcal{E}^\dagger(Q)] \le \mathbf{W}^{>c_1 w^d}[\mathcal{E}^\dagger(Q)] = \mathbf{W}^{>c_1 w^d}[\mathcal{E}^\dagger(Q) - M_Q^{(w)}] \le \|\mathcal{E}^\dagger(Q) - M_Q^{(w)}\|_{2,\mathrm{norm}}^2 \le K_0 (G+1)^{\alpha_0} 2^{-\beta_0 w}.$$
Summing over $Q \in \{X, Y, Z\}$ via Theorem 2 Part 1 yields $\mathbf{W}^{>k}[\Phi_{\mathcal{E}}] \le \frac{3}{4} K_0 (G+1)^{\alpha_0} 2^{-\beta_0 w}$. For $k < c_1 + 1$, $\mathbf{W}^{>k}[\Phi_{\mathcal{E}}] \le 1$, which is absorbed into $K$.

**($\Leftarrow$)** Set $M_Q^{(w)} := \sum_{|P| \le w^d} \widehat{\mathcal{E}^\dagger(Q)}(P) P$. By Parseval's identity and Theorem 2 Part 1 (applied at $k = w^d + 1$, or at $k = w^d$ since $\mathbf{W}^{>w^d}[\mathcal{E}^\dagger(Q)] \le \mathbf{W}^{>w^d - 1}[\mathcal{E}^\dagger(Q)]$),
$$\|\mathcal{E}^\dagger(Q) - M_Q^{(w)}\|_{2,\mathrm{norm}}^2 = \mathbf{W}^{>w^d}[\mathcal{E}^\dagger(Q)] = 4 \cdot \frac{1}{4}\mathbf{W}^{>w^d}[\mathcal{E}^\dagger(Q)] \le 4\,\mathbf{W}^{>w^d + 1}[\Phi_{\mathcal{E}}] \le 4\,\mathbf{W}^{>w^d}[\Phi_{\mathcal{E}}] \le 4 K (G+1)^\alpha 2^{-\beta w}.$$
Note that the factor $4$ is exact and sharp on classical channels where $\mathcal{E}^\dagger(X) = \mathcal{E}^\dagger(Y) = 0$. $\square$

### Structural Diagnosis of the Remaining Open Gap (revised in Revision 2)

By Proposition 6, proving quantum LMN at depth $d$ with $a = \operatorname{poly}(n)$ ancillae is the same as bounding the Pauli-truncation error of $\mathcal{E}^\dagger(Q)$; Proposition 6 does not make this easier. Theorem 3 (the explicit-constant form of [1, Theorem 18]) bounds it with an extra factor $2^a$ coming from full-space gate deletion. Theorem 5 shows on one explicit depth-$2$ family that the per-gate full-space error of the deleted gate understates the channel error by the factor $R(a,r) = 2^{a+1}(1-2^{-r})^a$, even though the Pauli spectrum of that family is concentrated; this is an exact instance of the obstruction described in [8, Section 2.4], not a new barrier, and it says nothing about other approximation schemes. For the current state of the problem after OpenAI's proof of $\mathrm{Parity} \notin \mathsf{QAC}^0$ (product-projection localization), see the exposition and Open Problem 8.1 of [2]; this note does not restate their quantitative bounds.
