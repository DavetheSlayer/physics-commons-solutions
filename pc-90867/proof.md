# Partial Progress on PC-90867: Exact $\mathbb{F}_2$-Symplectic Dichotomies, Disorder-Free Walsh–Hadamard Polymer Identities, Coherent Cylinder Resummation, and Rational Certificates for the Rotated Surface Code under Uniform Coherent $Z$-Rotations

## 1. Model, Notation, and Scope

We work directly on the exact $d \times d$ rotated surface code ($d \ge 2$, $N = d^2$) defined in PC-90867 (`#7220`). One qubit sits on each site $(a, b) \in V := \{0, \dots, d-1\}^2$. For $0 \le i, j \le d$, let
$$
f_{ij} := \{(i-1, j-1), (i-1, j), (i, j-1), (i, j)\} \cap V.
$$
The stabilizer generators are:
- **Bulk faces** ($1 \le i, j \le d-1$, weight $4$): $X_f = \prod_{q \in f} X_q$ if $i + j$ is odd ($f \in F_X$), and $Z_f = \prod_{q \in f} Z_q$ if $i + j$ is even ($f \in F_Z$).
- **$Z$-boundary faces** ($i \in \{0, d\}$, $1 \le j \le d-1$, weight $2$): only $i + j$ even ($f \in F_Z$).
- **$X$-boundary faces** ($j \in \{0, d\}$, $1 \le i \le d-1$, weight $2$): only $i + j$ odd ($f \in F_X$).

The logical operators are $Z_L = Z_{\ell_Z}$ on the column $\ell_Z = \{(a, 0) : 0 \le a \le d-1\}$ and $X_L = X_{\ell_X}$ on the row $\ell_X = \{(0, b) : 0 \le b \le d-1\}$. Let $\mathcal{S}_X = \langle f : f \in F_X \rangle \subset \mathbb{F}_2^N$ and $\mathcal{S}_Z = \langle f : f \in F_Z \rangle \subset \mathbb{F}_2^N$ denote the $X$- and $Z$-stabilizer spaces.

Under the uniform coherent $Z$-rotation $U_\theta = \prod_{q \in V} e^{i\theta Z_q}$ ($0 < \theta < \pi/4$, $c := \cos\theta$, $s := \sin\theta$), for each syndrome $s \in \{0, 1\}^{F_X}$ (context distinguishes syndrome $s$ from $\sin\theta$) and logical class $\mu \in \{0, 1\}$, the exact amplitude is
$$
A_{s, \mu}(d, \theta) = \sum_{\substack{E \subset V \\ \partial E = s,\ \mu(E) = \mu}} (\cos\theta)^{N - |E|} (i\sin\theta)^{|E|},
$$
where $\partial E = (|E \cap f| \bmod 2)_{f \in F_X}$ and $\mu(E) = |E \cap \ell_X| \bmod 2$. Two subsets $E, E' \subset V$ lie in the same coset $\mathcal{C}_{s,\mu} := \{E : \partial E = s,\ \mu(E) = \mu\}$ if and only if $E \triangle E' \in \mathcal{S}_Z$. The syndrome probability and signed logical bias are
$$
p(s) := |A_{s,0}(d,\theta)|^2 + |A_{s,1}(d,\theta)|^2, \qquad \Delta(s) := |A_{s,0}(d,\theta)|^2 - |A_{s,1}(d,\theta)|^2,
$$
satisfying $\sum_s p(s) = 1$, and the optimal Pauli decoding entanglement fidelity is
$$
P(d, \theta) = \sum_s \max\bigl(|A_{s,0}(d,\theta)|^2, |A_{s,1}(d,\theta)|^2\bigr) = \frac{1}{2} + \frac{1}{2} \sum_s |\Delta(s)| \in \left[\frac{1}{2}, 1\right].
$$

**Honest scope statement.** The full Task ($\lim_{d\to\infty} P(d, \theta) = 1$ for every fixed $\theta \in (0, \pi/4)$, or a disproof) and the Milestone ($\theta \in [0.15\pi, \pi/4)$) remain open. This package collects five theorems on the exact PC-90867 model—covering all $d \ge 2$ (both even and odd) and all $\theta \in (0, \pi/4]$—together with a zero-dependency pure-rational verification certificate (`verify_certificate.py`). Several of these statements were already known; the next subsection records which, and what this package adds.

### Relation to earlier work (added in Revision 2)

We checked three earlier sources and found the following overlaps (the third, Tamiya–Koashi, was added in Revision 3 at the maintainer's request). Equation and theorem numbers below were read from the sources themselves: arXiv:2611.13098v1 (abstract page and PDF), arXiv:2609.20708v1 (abstract page and full text), and the paper of L. Eriksson as distributed in the author's repository `lluiseriksson/coherent-css-dichotomy` (`paper/main.pdf`), whose title, abstract and DOI match the Zenodo record 10.5281/zenodo.24644559.

- **L. Eriksson**, "Universal Even-Odd Coherent-Error Parity Dichotomy, Swap-Point Criticality, and Exact-Q Decoding Certificates for CSS Quantum Codes", Zenodo (2026), https://zenodo.org/records/24644559 (DOI 10.5281/zenodo.24644559).
  - Theorem 2.1 (for every $[[n,1,d]]$ CSS code with even-weight $Z$-stabilizers) contains our Theorem 1(2) (phase-parity law) and both halves of our Theorem 5(1) (unit CPTP fidelity for odd $|L_Z|$; optimality of maximum-likelihood Pauli recovery for even $|L_Z|$).
  - Corollary 2.3 (via his Theorem 2.2) contains the even-$d$ part of our Theorem 1(4) in both orientations: $P(d,\pi/4) = \frac{1}{2}$ in the PC-90867 orientation and $P^{\mathrm{swap}}(d,\pi/4) = 1$ in the swapped orientation, with the same boundary-column witness.
  - Proposition 2.5(b), Eq. (11), contains our Theorem 4(1): for the same $d = 2$ code ($H_Z = [1111]$, $H_X = [1010, 0101]$) it gives $F = 1 - 2p + 2p^2$ with $p = \sin^2\theta$, which equals $\frac{1 + \cos^2 2\theta}{2}$ (checked exactly in `P18`).
- **X.-D. Dai, Z.-Q. Wan, X. Dai, G.-Y. Zhu**, "Surface codes with coherent errors: optimal decoding and finite-size crossovers", arXiv:2611.13098 (2026), https://arxiv.org/abs/2611.13098.
  - Eqs. (21)–(24) contain the phase-parity law (our Theorem 1(2)).
  - Eqs. (39)–(41) (proved in their Appendix A.6, Eqs. (A37)–(A46)) contain $P(d, \pi/4) = \frac{1}{2}$ for every $d$ (our Theorem 1(4), original orientation).
  - Eqs. (37)–(38) contain the optimality of Pauli (maximum-likelihood) recovery over syndrome-conditioned CPTP recoveries for even $d$, and Eqs. (25)–(26) and (30) contain exact unitary recoverability for odd $d$ (our Theorem 5(1)).
  - Eqs. (32)–(34), with $I_c(s) = h_2(\frac{1+m_s}{2})$ from their Eq. (20), are coherent-information bounds closely related to our Theorem 5(2). Their parameter satisfies $m_s^2 = 1 - r(s)^2$ for even $d$ (checked exactly in `P18`), and the equivalence "$P \to 1$ iff $I_c \to \ln 2$" in our Theorem 5(2) is their Eq. (34).
  - Eqs. (42)–(45) contain the complex-coupling Ising form ($e^{-2\beta_p} = i\tan\theta$) of our Theorem 2(4).
  - Eqs. (87)–(90) (the "complement relation") contain the amplitude identity of our Theorem 1(3).
- **S. Tamiya, M. Koashi**, "Proof of a positive coherent-error threshold for topological quantum codes", arXiv:2609.20708 (2026), https://arxiv.org/abs/2609.20708 (credited in Revision 3).
  - Their Fourier/polymer representation (Sec. VI.2 and Sec. VII.1: phases $f_{\alpha}$ of Eq. (89), convolution $g_{\alpha,\beta}$ of Eq. (92), and Lemma 5, Eqs. (103)–(106), with activity $i\tan 2\theta$) contains the identities of our Theorem 2(1). Their Eq. (93) expresses the products $A_{s,u} A_{s,v}$; for the products $A_{s,u}^* A_{s,v}$ needed here one conjugates one amplitude, i.e. replaces $f_\alpha$ by $\overline{f_\alpha}$ in Eq. (92). The same factorization then holds with the active qubits $W = \operatorname{supp}(\mu\ell_X + xH_X)$ instead of their complement and with weight $-i\tan 2\theta$, and averaging over $\alpha$ gives our four identities; for the cosets that occur, the sign of $i$ does not matter (Section 3, Part 1). This is only a relabelling of the Fourier variable, as the maintainer noted, and is checked exactly in `P19`, which also checks their Lemma 5 as published.
  - Their Theorem 1 (Eqs. (60)–(65)), applied to the rotated surface code in Eq. (66) ($(r, c) = (4, 2)$, $\Delta_0 = 6$, $\delta_{\mathrm{th}} = 1/(e(6e+7))$), gives $1 - P(d,\theta) \le d^2 e^{-b d}$ with $b = \frac{1}{2}\log(\delta_{\mathrm{th}}/\tan 2\theta) > 0$ for every angle with $\tan 2\theta < \delta_{\mathrm{th}}$, a constant independent of $d$; hence $P(d,\theta) \to 1$ at every fixed angle below that constant. Their $F_e^{\mathrm{ML}}$ (Eq. (59)) is our $P(d,\theta)$. This is stronger than the limit statement in our Theorem 3(1), which covers only angles $\theta_d$ of order $1/d$.
  - Their Remark in Sec. VI.1, Eqs. (84)–(88), contains the phase-blind bound of our Theorem 3(2) (their Eq. (86) combined with Eq. (81) is $1 - P \le \frac{1}{2} Z^{(1)}_{\mathrm{Ising}}(\sin 2\theta)$ for $k = 1$), together with the lower bound $Z^{(1)}_{\mathrm{Ising}}(t) \ge t^{d} (1 + t^4)^{|F_Z|}$ of their Eq. (88). That bound is stronger than our direct lower bound $x^d (1+x^4)^{M'_d}$, since $M'_d \le |F_Z|$; both are checked exactly against $Z^{(1)}_{\mathrm{Ising}}$ for $2 \le d \le 5$ in `P20`.

**What we regard as new here** (we did not find these statements in any of the three sources; this is not a claim that they appear nowhere else):
- the explicit $\mathbb{F}_2$ proof that $B$ is non-degenerate on $\mathcal{S}_Z$ for odd $d$ (Eriksson's Section 2.4 asserts the corresponding fact without proof), and the resulting exact uniformity $p(s) = 2^{-(d^2-1)/2}$ at $\theta = \pi/4$ for odd $d$ (Theorem 1(4));
- the closed form $\widehat{\Delta}(0) = (\cos 2\theta)^{d-2m}(\cos 4\theta)^m$ evaluated from the Theorem 2(1) identities, and the Parseval sandwich (Theorem 2(2)–(3)); the identities of Theorem 2(1) themselves are due to Tamiya–Koashi (Revision 3);
- in Theorem 3(1), the cylinder-resummation lemma for an arbitrary Pauli decoder and the explicit finite-size inequality $\sqrt{1 - P(d,\theta)} \le \sum_{j=t}^{d^2} \binom{j-1}{t-1} c^{j-t} s^t \le (2 e d \sin\theta)^{d/2}$, which holds at every $d$ and every angle and is non-trivial at small $d$ for some angles where the hypothesis of Tamiya–Koashi Theorem 1 fails (for example $d = 3$, $\theta = \arctan(40/399)$: $\tan 2\theta = \frac{31920}{157601} > \delta_{\mathrm{th}}$, while $1 - P \le \mathrm{cyl}^2 < \frac{1}{2}$; `P20`). Their Theorem 1 is the stronger asymptotic statement; the limit in our Theorem 3(1) follows from it and is not claimed as new;
- in Theorem 3(2), only the explicit worked example of where the phase-blind bound becomes trivial ($d_0 \le 10$ at $\theta = \arctan(5/12)$, exact evaluation at $\theta = \arctan(3/4)$); the bound itself and an exponential lower bound on $Z^{(1)}_{\mathrm{Ising}}$ are due to Tamiya–Koashi (Revision 3);
- the near-$\pi/4$ ceiling (Theorem 3(3));
- the rational non-monotonicity and coherent-vs-incoherent certificates (Theorem 4(2)–(3));
- the particular form $(2P-1)^2 \le I_c/\ln 2 \le 2P-1$ of the coherent-information sandwich (Theorem 5(2)); its content is close to Dai et al. Eqs. (32)–(34).

The remaining statements (Theorem 1(2), 1(3), the endpoint values in Theorem 1(4), Theorem 2(1), Theorem 2(4), the limit statement in Theorem 3(1), the phase-blind bound in Theorem 3(2), Theorem 4(1), Theorem 5(1)) are re-derivations of the results credited above, included so that the package is self-contained.

---

## 2. Theorem 1: Exact $\mathbb{F}_2$-Symplectic Structure, Even–Odd Parity Dichotomy, $\pi/4$ Symmetry, and $\theta = \pi/4$ Endpoint Dichotomy

### Theorem 1
For every integer $d \ge 2$:
1. **Exact stabilizer counts and row-spanning lemma:**
   - If $d$ is odd, $|F_X| = |F_Z| = \frac{d^2 - 1}{2}$. If $d$ is even, $|F_X| = \frac{d^2}{2}$ and $|F_Z| = \frac{d^2 - 2}{2}$. In all cases $|F_X| + |F_Z| = d^2 - 1$, every $X$-face commutes with every $Z$-face, $\partial \ell_Z = 0$, and $\mu(\ell_Z) = 1$.
   - For every row index $a \in \{0, \dots, d-2\}$, let $\ell_X^{(a)} := \{(a, b) : 0 \le b \le d-1\}$. Then
     $$
     \ell_X^{(a)} \triangle \ell_X^{(a+1)} = \bigoplus_{\substack{0 \le j \le d \\ a + 1 + j \text{ odd}}} f_{a+1, j} \in \mathcal{S}_X.
     $$
     Hence every $D \subset V$ with $\partial D = 0$ and $\mu(D) = 1$ satisfies $|D \cap \ell_X^{(a)}| \equiv 1 \pmod 2$ for every row $a \in \{0, \dots, d-1\}$; in particular, $D$ intersects every row and has $|D| \ge d$.

2. **Even–odd phase-parity dichotomy:** For every $\theta \in (0, \pi/2)$ and every syndrome $s \in \{0, 1\}^{F_X}$:
   - If $d$ is odd, $A_{s,0}(d,\theta)^* A_{s,1}(d,\theta) \in i\mathbb{R}$ is purely imaginary, so the conditional syndrome distributions on $|\bar{0}\rangle$ and $|\bar{1}\rangle$ are identical: $p(s \mid \bar{0}) = p(s \mid \bar{1}) = p(s)$.
   - If $d$ is even, $A_{s,0}(d,\theta)^* A_{s,1}(d,\theta) \in \mathbb{R}$ is purely real.

3. **Exact $\pi/4$ reflection symmetry:** For every $\theta \in [0, \pi/2]$ and every $(s, \mu)$,
   $$
   A_{s, \mu}\!\left(d, \frac{\pi}{2} - \theta\right) = i^{d^2} A_{s, \mu \oplus (d \bmod 2)}(d, \theta)^*, \qquad P\!\left(d, \frac{\pi}{2} - \theta\right) = P(d, \theta).
   $$

4. **$\theta = \pi/4$ endpoint dichotomy (original vs. swapped orientation; endpoint values due to Dai et al. and Eriksson, see Section 1):**
   - In the PC-90867 orientation, for **every** $d \ge 2$ and every $s \in \{0, 1\}^{F_X}$, $|A_{s,0}(d, \pi/4)| = |A_{s,1}(d, \pi/4)|$, and therefore $P(d, \pi/4) = \frac{1}{2}$. Moreover, for every odd $d \ge 3$, the syndrome distribution at $\theta = \pi/4$ is exactly uniform:
     $$
     |A_{s,0}(d, \pi/4)|^2 = |A_{s,1}(d, \pi/4)|^2 = 2^{-(d^2 + 1)/2}, \qquad p(s) = 2^{-(d^2 - 1)/2} \qquad \forall s \in \{0, 1\}^{F_X}.
     $$
   - In the swapped orientation (exchanging $X$- and $Z$-type faces, with $\ell_Z^{\mathrm{swap}} = \{(0, b)\}$ and $\ell_X^{\mathrm{swap}} = \{(a, 0)\}$), for **every even** $d \ge 2$ and every $s$,
     $$
     A_{s,0}^{\mathrm{swap}}(d, \pi/4) \, A_{s,1}^{\mathrm{swap}}(d, \pi/4) = 0, \qquad P^{\mathrm{swap}}(d, \pi/4) = 1.
     $$

### Proof of Theorem 1
**Part 1.** Among the $(d-1)^2$ bulk pairs $(i, j) \in \{1, \dots, d-1\}^2$:
- If $d$ is odd, $d - 1$ is even, so $(d-1)^2/2$ bulk faces have $i+j$ odd and $(d-1)^2/2$ have $i+j$ even. On the $X$-boundaries ($j \in \{0, d\}$, $1 \le i \le d-1$, $i+j$ odd), $j=0$ contributes $(d-1)/2$ odd $i$ and $j=d$ contributes $(d-1)/2$ even $i$, giving $d-1$ faces; similarly $d-1$ boundary $Z$-faces. Thus $|F_X| = |F_Z| = (d-1)^2/2 + (d-1) = (d^2-1)/2$.
- If $d$ is even, $\{1, \dots, d-1\}$ has $d/2$ odd and $(d-2)/2$ even integers. Hence $i+j$ is odd on $2(d/2)((d-2)/2) = (d^2 - 2d)/2$ bulk faces and even on $(d/2)^2 + ((d-2)/2)^2 = (d^2 - 2d + 2)/2$ bulk faces. On the $X$-boundaries ($j \in \{0, d\}$ both even), $i+j$ odd selects $d/2$ odd $i$ on each side ($d$ faces total), giving $|F_X| = d^2/2$. On the $Z$-boundaries ($i \in \{0, d\}$ both even), $i+j$ even selects $(d-2)/2$ even $j$ on each side ($d-2$ faces total), giving $|F_Z| = (d^2 - 2)/2$.

Two faces $f_{ij} \in F_X$ ($i+j$ odd) and $f_{i'j'} \in F_Z$ ($i'+j'$ even) have index difference $(i-i', j-j')$ with odd sum, so if they intersect they share an edge of length $2$ ($|f_{ij} \cap f_{i'j'}| \in \{0, 2\}$). For each $a \in \{0, \dots, d-2\}$ and each $b \in \{0, \dots, d-1\}$, exactly one of $j = b$ and $j = b+1$ has $a + 1 + j$ odd; thus each site $(a, b)$ and $(a+1, b)$ belongs to exactly one $X$-face $f_{a+1, j}$ with $a+1+j$ odd, establishing $\ell_X^{(a)} \triangle \ell_X^{(a+1)} = \bigoplus_{a+1+j \text{ odd}} f_{a+1, j} \in \mathcal{S}_X$. If $\partial D = 0$ and $\mu(D) = 1$, then $|D \cap \ell_X^{(a)}| \equiv |D \cap \ell_X| = 1 \pmod 2$ for every $a$, so $D$ meets all $d$ rows and $|D| \ge d$.

**Part 2.** Every generator $f \in F_Z$ has even weight ($2$ or $4$), so $|g| \equiv 0 \pmod 2$ for all $g \in \mathcal{S}_Z$. For any $E_0 \in \mathcal{C}_{s,0}$ and $g \in \mathcal{S}_Z$, $|E_0 \triangle g| = |E_0| + |g| - 2|E_0 \cap g| \equiv |E_0| \pmod 2$, whence $i^{|E_0 \triangle g|} = i^{|E_0|} \cdot (\pm 1)$ and $A_{s,0} \in i^{|E_0|} \mathbb{R}$. Since $\mathcal{C}_{s,1} = (E_0 \triangle \ell_Z) \triangle \mathcal{S}_Z$ and $|\ell_Z| = d$, we have $|E_0 \triangle \ell_Z \triangle g| \equiv |E_0| + d \pmod 2$, so $A_{s,1} \in i^{|E_0| + d} \mathbb{R}$. Therefore $A_{s,0}^* A_{s,1} \in i^d \mathbb{R}$, which is purely imaginary for odd $d$ and purely real for even $d$. On the code space, $\Pi_s U_\theta |\bar{0}\rangle = Z_{E_0}(A_{s,0} + A_{s,1})|\bar{0}\rangle$ and $\Pi_s U_\theta |\bar{1}\rangle = Z_{E_0}(A_{s,0} - A_{s,1})|\bar{1}\rangle$, so $p(s \mid \bar{0}) - p(s \mid \bar{1}) = 4\operatorname{Re}(A_{s,0}^* A_{s,1})$, which vanishes identically for odd $d$.

**Part 3.** Replacing $\theta$ by $\frac{\pi}{2} - \theta$ exchanges $\cos\theta \leftrightarrow \sin\theta$. Under the bijection $E \mapsto E^c := V \setminus E$, every $f \in F_X$ has even weight so $\partial(E^c) = \partial E$, while $\mu(E^c) = d - \mu(E) \equiv \mu(E) + d \pmod 2$. Moreover,
$$
(\sin\theta)^{N - |E|} (i\cos\theta)^{|E|} = i^N (\cos\theta)^{|E|} (-i\sin\theta)^{N - |E|} = i^N \bigl[(\cos\theta)^{N - |E^c|} (i\sin\theta)^{|E^c|}\bigr]^*.
$$
Summing over $E \in \mathcal{C}_{s,\mu}$ gives $A_{s,\mu}(d, \frac{\pi}{2} - \theta) = i^{d^2} A_{s, \mu \oplus (d \bmod 2)}(d, \theta)^*$, which preserves $\max(|A_{s,0}|^2, |A_{s,1}|^2)$ for every $s$, hence $P(d, \frac{\pi}{2} - \theta) = P(d, \theta)$.

**Part 4.** At $\theta = \pi/4$, $\cos\theta = \sin\theta = 2^{-1/2}$, so for any $E_0 \in \mathcal{C}_{s,0}$,
$$
A_{s,0}(d, \pi/4) = 2^{-N/2} i^{|E_0|} \sum_{g \in \mathcal{S}_Z} i^{|g|} (-1)^{|E_0 \cap g|}, \qquad
A_{s,1}(d, \pi/4) = 2^{-N/2} i^{|E_0 \triangle \ell_Z|} \sum_{g \in \mathcal{S}_Z} i^{|g|} (-1)^{|(E_0 \triangle \ell_Z) \cap g|}.
$$
Because $|g \triangle h| = |g| + |h| - 2|g \cap h|$, the map $g \mapsto i^{|g|} = (-1)^{|g|/2}$ is an $\mathbb{F}_2$-quadratic character on $\mathcal{S}_Z \cong \mathbb{F}_2^{|F_Z|}$ with associated alternating bilinear form $B(g, h) := |g \cap h| \bmod 2$ ($B(g, g) = |g| \bmod 2 = 0$).

- *Original orientation, even $d \ge 2$:* A bulk $Z$-face $f_{ij}$ touches $\ell_Z = \{(a, 0)\}$ only when $j = 1$, in which case $|f_{i,1} \cap \ell_Z| = 2 \equiv 0 \pmod 2$. A boundary $Z$-face $f_{ij}$ ($i \in \{0, d\}$, $i+j$ even) touches $\ell_Z$ only when $j = 1$; since $0 + 1$ and $d + 1$ are both odd for even $d$, no boundary $Z$-face touches $\ell_Z$. Thus $|\ell_Z \cap f| \equiv 0 \pmod 2$ for every $f \in F_Z$, hence $|(E_0 \triangle \ell_Z) \cap g| \equiv |E_0 \cap g| \pmod 2$ for every $g \in \mathcal{S}_Z$. Therefore $A_{s,1}(d, \pi/4) = (-1)^{|E_0 \cap \ell_Z| + d/2} A_{s,0}(d, \pi/4)$, giving $|A_{s,0}| = |A_{s,1}|$ pointwise and $P(d, \pi/4) = \frac{1}{2}$.

- *Original orientation, odd $d \ge 3$:* Group the $|F_Z| = (d^2 - 1)/2$ generators $f_{ij} \in F_Z$ ($0 \le i \le d$, $1 \le j \le d-1$, $i + j$ even) into $d - 1$ blocks indexed by $j = 1, 2, \dots, d-1$. Each block has size $m = (d+1)/2$: for odd $j$, $i \in \{1, 3, \dots, d\}$; for even $j$, $i \in \{0, 2, \dots, d-1\}$. Two $Z$-faces $f_{ij}, f_{i'j'}$ share $1$ qubit if and only if $|i - i'| = 1$ and $|j - j'| = 1$, and $0$ qubits otherwise. Ordering each block by increasing $i$, the matrix of $B$ over $\mathbb{F}_2$ is $(d-1) \times (d-1)$ block-tridiagonal with zero diagonal blocks; between odd $j$ and even $j \pm 1$, the $m \times m$ off-diagonal block $A$ has $A_{k, k} = 1$ and $A_{k, k+1} = 1$ (upper bidiagonal with $1$'s on the diagonal, hence invertible over $\mathbb{F}_2$ with $\det_{\mathbb{F}_2}(A) = 1$). Let $x = (x_1, \dots, x_{d-1}) \in \ker_{\mathbb{F}_2}(B)$ with $x_j \in \mathbb{F}_2^m$. From odd block rows $j = 1, 3, \dots, d-2$: $A x_2 = 0 \implies x_2 = 0$, then $A x_2 + A x_4 = 0 \implies x_4 = 0$, and inductively $x_{2k} = 0$ for all even indices. From even block rows starting at the bottom ($j = d-1$, which is even): $A^T x_{d-2} = 0 \implies x_{d-2} = 0$, then $A^T x_{d-4} + A^T x_{d-2} = 0 \implies x_{d-4} = 0$, and inductively $x_{2k-1} = 0$ for all odd indices. Thus $\ker_{\mathbb{F}_2}(B) = \{0\}$.

  Now, for any non-degenerate quadratic character $\chi(g) = (-1)^{Q(g)}$ on $\mathbb{F}_2^{2r}$ and any linear functional $L : \mathbb{F}_2^{2r} \to \mathbb{F}_2$,
  $$
  \left|\sum_{g \in \mathbb{F}_2^{2r}} (-1)^{Q(g) + L(g)}\right|^2 = \sum_{g, h} (-1)^{Q(g) + Q(g \oplus h) + L(h)} = \sum_{h \in \mathbb{F}_2^{2r}} (-1)^{Q(h) + L(h)} \sum_{g \in \mathbb{F}_2^{2r}} (-1)^{B(g, h)} = 2^{2r},
  $$
  because $\sum_g (-1)^{B(g, h)} = 2^{2r} \delta_{h, 0}$ by non-degeneracy of $B$. Setting $2r = |F_Z| = (d^2 - 1)/2$ yields
  $$
  |A_{s,0}(d, \pi/4)|^2 = |A_{s,1}(d, \pi/4)|^2 = 2^{-d^2} \cdot 2^{(d^2 - 1)/2} = 2^{-(d^2 + 1)/2}
  $$
  for every $s \in \{0, 1\}^{F_X}$, proving both uniformity $p(s) = 2^{-(d^2 - 1)/2}$ and $P(d, \pi/4) = \frac{1}{2}$.

- *Swapped orientation, even $d \ge 2$:* The boundary $Z^{\mathrm{swap}}$-faces along $j = 0$ are $f_{2k-1, 0} = \{(2k-2, 0), (2k-1, 0)\}$ for $k = 1, \dots, d/2$. They are pairwise disjoint, so their sum is the full column
  $$
  r := \bigoplus_{k=1}^{d/2} f_{2k-1, 0} = \{(a, 0) : 0 \le a \le d-1\} \in \mathcal{S}_Z^{\mathrm{swap}}.
  $$
  We have $|r| = d$ (even), so $i^{|r|} = (-1)^{d/2}$. For every $f \in F_Z^{\mathrm{swap}}$: if $f = f_{2k-1, 0}$ then $|r \cap f| = 2$; if $f = f_{2k, 1}$ (bulk touching column $0$) then $r \cap f = \{(2k-1, 0), (2k, 0)\}$ has size $2$; all other $f \in F_Z^{\mathrm{swap}}$ have $j \ge 2$ and $|r \cap f| = 0$. Hence $r \in \ker_{\mathbb{F}_2}(B^{\mathrm{swap}})$. On the other hand, $r \cap \ell_Z^{\mathrm{swap}} = \{(0, 0)\}$ has size $1$. Re-indexing $g \mapsto g \triangle r$ in the sum for $A_{s,\mu}^{\mathrm{swap}}(d, \pi/4)$ multiplies every term by the constant factor
  $$
  i^{|r|} (-1)^{|E_\mu \cap r|} = (-1)^{d/2 + |E_0 \cap r| + \mu}.
  $$
  As $\mu$ ranges over $\{0, 1\}$, exactly one class receives factor $-1$ and therefore satisfies $A_{s,\mu}^{\mathrm{swap}}(d, \pi/4) = 0$. Thus $A_{s,0}^{\mathrm{swap}} A_{s,1}^{\mathrm{swap}} = 0$ pointwise for every $s$, and $P^{\mathrm{swap}}(d, \pi/4) = \sum_s p^{\mathrm{swap}}(s) = 1$. $\blacksquare$

---

## 3. Theorem 2: Exact Walsh–Hadamard Polymer Representation, Trivial-Decoder Exact Law, Parseval / Rényi-2 Sandwich, and Complex Ising Identity

### Theorem 2
For every $d \ge 2$, every $\theta \in [0, \pi/2]$, and every $\alpha \in \mathbb{F}_2^{F_X}$, let $S(\alpha) := \bigoplus_{f \in F_X:\ \alpha_f = 1} f \subset V$ be the support of the $X$-stabilizer $X(\alpha) = \prod_{f:\ \alpha_f = 1} X_f$. Then:

1. **Disorder-free Walsh–Hadamard polymer identities (due to Tamiya–Koashi, arXiv:2609.20708, Lemma 5, Eqs. (103)–(106), after conjugating one amplitude; re-derived here):**
   $$
   \widehat{p}(\alpha) := \sum_s (-1)^{\alpha \cdot s} p(s) = \sum_{\substack{D \in \mathcal{S}_Z \\ D \subset S(\alpha)}} (\cos 2\theta)^{|S(\alpha)| - |D|} (i\sin 2\theta)^{|D|},
   $$
   $$
   \widehat{\Delta}(\alpha) := \sum_s (-1)^{\alpha \cdot s} \Delta(s) = \sum_{\substack{D \in \mathcal{S}_Z \\ D \subset S(\alpha) \triangle \ell_X}} (\cos 2\theta)^{|S(\alpha) \triangle \ell_X| - |D|} (i\sin 2\theta)^{|D|},
   $$
   $$
   \widehat{2\operatorname{Re}(A_{s,0}^* A_{s,1})}(\alpha) = \sum_{\substack{D \in \ell_Z \triangle \mathcal{S}_Z \\ D \subset S(\alpha)}} (\cos 2\theta)^{|S(\alpha)| - |D|} (i\sin 2\theta)^{|D|},
   $$
   $$
   \widehat{2i\operatorname{Im}(A_{s,0}^* A_{s,1})}(\alpha) = \sum_{\substack{D \in \ell_Z \triangle \mathcal{S}_Z \\ D \subset S(\alpha) \triangle \ell_X}} (\cos 2\theta)^{|S(\alpha) \triangle \ell_X| - |D|} (i\sin 2\theta)^{|D|}.
   $$

2. **Exact closed-form syndrome-averaged logical bias (trivial decoder):** Setting $m := \lfloor (d-1)/2 \rfloor$,
   $$
   \widehat{\Delta}(0) = \sum_s \bigl(|A_{s,0}(d,\theta)|^2 - |A_{s,1}(d,\theta)|^2\bigr) = (\cos 2\theta)^{d - 2m} (\cos 4\theta)^m.
   $$
   In particular, the syndrome-blind (trivial) Pauli decoder fidelity $P_{\mathrm{triv}}(d,\theta) = \frac{1}{2}(1 + \widehat{\Delta}(0))$ equals $\frac{1}{2}$ identically at $\theta = \pi/8$ for all $d \ge 3$, drops strictly below $\frac{1}{2}$ when $\theta \in (\pi/8, \pi/4)$ and $m$ is odd, and satisfies $|P_{\mathrm{triv}}(d, \theta) - \frac{1}{2}| \to 0$ exponentially in $d$ for every fixed $\theta \in (0, \pi/4)$.

3. **Exact Parseval / Rényi-2 identity and universal fidelity sandwich:**
   $$
   \sum_s 4 |A_{s,0}(d,\theta)|^2 |A_{s,1}(d,\theta)|^2 = \frac{1}{2^{|F_X|}} \sum_{\alpha \in \mathbb{F}_2^{F_X}} \bigl(\widehat{p}(\alpha)^2 - \widehat{\Delta}(\alpha)^2\bigr),
   $$
   and with $r(s) := |\Delta(s)| / p(s) \in [0, 1]$ (on $\{s : p(s) > 0\}$),
   $$
   \frac{1}{2} + \frac{1}{2} \mathbb{E}_p[r(s)^2] \le P(d, \theta) \le \frac{1}{2} + \frac{1}{2} \sqrt{\mathbb{E}_p[r(s)^2]},
   $$
   equivalently $(2P(d,\theta) - 1)^2 \le \mathbb{E}_p[r(s)^2] \le 2P(d,\theta) - 1$.

4. **Exact 2D complex-coupling Ising partition function:** Parameterizing $g \in \mathcal{S}_Z$ by Ising spins $\tau \in \{\pm 1\}^{F_Z}$ via $\sigma_q(\tau) := \prod_{f \in F_Z:\ q \in f} \tau_f$, and letting $\eta_q(E) := (-1)^{\mathbf{1}_{q \in E}}$ for any representative $E_\mu(s) \in \mathcal{C}_{s,\mu}$,
   $$
   A_{s, \mu}(d, \theta) = 2^{-N} e^{i N \theta} \sum_{\tau \in \{\pm 1\}^{F_Z}} \prod_{q \in V} \bigl(1 + e^{-2i\theta} \eta_q(E_\mu(s)) \sigma_q(\tau)\bigr).
   $$

### Proof of Theorem 2
**Part 1.** For any subset $W \subset V$ and any coset $\mathcal{K} \in \{\mathcal{S}_Z, \ell_Z \triangle \mathcal{S}_Z\}$, consider
$$
\Phi(W, \mathcal{K}) := \sum_{\substack{E, E' \subset V \\ E \triangle E' \in \mathcal{K}}} (-1)^{|E \cap W|} c^{2N - |E| - |E'|} (-is)^{|E|} (is)^{|E'|}.
$$
Substituting $D = E \triangle E' \in \mathcal{K}$, the sum over $E \subset V$ factors independently over all $q \in V$:
- $q \notin W, q \notin D$: $c^2 + (-is)(is) = c^2 + s^2 = 1$.
- $q \notin W, q \in D$: $(-ics) + (+ics) = 0$.
- $q \in W, q \notin D$: $c^2 - s^2 = \cos 2\theta$.
- $q \in W, q \in D$: $(-1)(-ics) + (+1)(+ics) = 2ics = i\sin 2\theta$.

Hence every $D \not\subset W$ vanishes, yielding
$$
\Phi(W, \mathcal{K}) = \sum_{\substack{D \in \mathcal{K} \\ D \subset W}} (\cos 2\theta)^{|W| - |D|} (i\sin 2\theta)^{|D|}.
$$
Since $(-1)^{\alpha \cdot \partial E} = (-1)^{|E \cap S(\alpha)|}$ and $(-1)^{\alpha \cdot \partial E + \mu(E)} = (-1)^{|E \cap (S(\alpha) \triangle \ell_X)|}$, taking $(W, \mathcal{K})$ equal to $(S(\alpha), \mathcal{S}_Z)$, $(S(\alpha) \triangle \ell_X, \mathcal{S}_Z)$, $(S(\alpha), \ell_Z \triangle \mathcal{S}_Z)$, and $(S(\alpha) \triangle \ell_X, \ell_Z \triangle \mathcal{S}_Z)$ yields the four identities (using $A_{s,0}^* A_{s,1} + A_{s,1}^* A_{s,0} = 2\operatorname{Re}(A_{s,0}^* A_{s,1})$ and $A_{s,0}^* A_{s,1} - A_{s,1}^* A_{s,0} = 2i\operatorname{Im}(A_{s,0}^* A_{s,1})$ when splitting the $E$-sum by $\mu(E) \in \{0, 1\}$). Note also that for $D \in \ell_Z \triangle \mathcal{S}_Z$, commutation with $X(\alpha)$ forces $|D \cap S(\alpha)|$ even and $|D \cap (S(\alpha) \triangle \ell_X)|$ odd, giving a second independent proof of Theorem 1(2).

*Relation to Tamiya–Koashi (added in Revision 3).* With $W = S(\alpha)$ or $S(\alpha) \triangle \ell_X$, $\Phi(W, \mathcal{K}) = (\cos 2\theta)^{|W|} \sum_{D \in \mathcal{K},\ D \subset W} (i\tan 2\theta)^{|D|}$ is their factorization $C_\mu \Xi_{\alpha|\mu}$ of Lemma 5 (Eqs. (103)–(106)) with one amplitude conjugated. In their notation $H_X$ is our $F_X$, $O_X$ is $\ell_X$, and their $A_{s,u}$ (Eqs. (49), (84)–(85)) equals our $A_{s,u}$. Writing $\tilde g_{\alpha,\beta}(x) := 2^{-|F_X|} \sum_y \overline{f_\alpha(y)} f_\beta(x+y)$, the computation of their Eq. (93) gives $\sum_s (-1)^{x \cdot s} A_{s,u}^* A_{s,v} = \frac{1}{4} \sum_{\alpha,\mu} (-1)^{\alpha(u+v) + \mu v} \tilde g_{\alpha,\alpha+\mu}(x)$. The qubit factor of $\tilde g$ is $1$ off $W := \operatorname{supp}(\mu \ell_X + x H_X)$ and $\cos 2\theta\,(1 - i\tan 2\theta\,(-1)^{(\alpha \ell_X)_j + (yH_X)_j})$ on it, so $\tilde g_{\alpha,\alpha+\mu}(x) = (\cos 2\theta)^{|W|} \sum_{c \in \ker H_X,\ c \subset W} (-i\tan 2\theta)^{|c|} (-1)^{|c \cap \alpha\ell_X|}$. Averaging over $\alpha$ keeps $c \in \mathcal{S}_Z$ (for $\widehat{p}$, $\widehat{\Delta}$) or $c \in \ell_Z \triangle \mathcal{S}_Z$ (for the interference terms), and the sign of $i$ drops out: $|c|$ is even in the first case, and in the fourth identity the extra factor $-1$ from $A_{s,0}^* A_{s,1} - A_{s,1}^* A_{s,0}$ cancels $(-i)^{|c|} = -i^{|c|}$ for odd $|c|$. `P19` checks this exactly, and `N16` checks that the unconjugated combination is not $\widehat{p}$.

**Part 2 (proof repaired in Revision 2).** At $\alpha = 0$, $S(0) \triangle \ell_X = \ell_X = \{(0, b) : 0 \le b \le d-1\}$ (row $0$). We show that $\{D \in \mathcal{S}_Z : D \subset \ell_X\}$ is spanned by the boundary faces $f_{0,2k}$, $1 \le k \le m$. (The first version argued that the bottom sites of the faces with maximal $i$ cannot be cancelled by faces with smaller $i$. That step is false when $i_{\max} = d$: for example, at $d = 3$ the faces $f_{3,1} = \{(2,0),(2,1)\}$ and $f_{2,2} = \{(1,1),(1,2),(2,1),(2,2)\}$ share the site $(2,1)$; see `N13`. The formula itself was correct.)

Since the $Z$-face generators are linearly independent, every $D \in \mathcal{S}_Z$ is $D = \bigoplus_{f \in G} f$ for a unique $G \subset F_Z$. Suppose $D \subset \ell_X$, so $D$ has no site in rows $1, \dots, d-1$. For $1 \le j \le d-1$ and a row $a$, write $e^{(a)}_j := \{(a, j-1), (a, j)\}$; the sets $e^{(a)}_1, \dots, e^{(a)}_{d-1}$ are the edges of a path on the $d$ sites of row $a$, and in any nonempty set of distinct path edges the left endpoint of the leftmost edge lies in exactly one of them, so their sum is nonzero; thus distinct path edges are linearly independent over $\mathbb{F}_2$.

- *Row $d-1$.* The $Z$-faces meeting row $d-1$ are the boundary faces $f_{d,j}$ ($d+j$ even) and the bulk faces $f_{d-1,j}$ ($d-1+j$ even), and each restricts to row $d-1$ as $e^{(d-1)}_j$. Each $j \in \{1, \dots, d-1\}$ occurs exactly once, so these restrictions are distinct path edges and hence independent. Because $D \cap \text{row } (d-1) = \emptyset$ (here $d - 1 \ge 1$), no face with $i \in \{d-1, d\}$ lies in $G$.
- *Rows $a = d-2, \dots, 1$ (induction).* Once all faces with $i > a$ are excluded from $G$, the only faces of $G$ that can meet row $a$ are the bulk faces $f_{a,j}$ (boundary $Z$-faces have $i \in \{0, d\}$). They restrict to the distinct path edges $e^{(a)}_j$ ($a + j$ even), which are independent, and $D \cap \text{row } a = \emptyset$ excludes them as well.

Hence $G$ consists of faces with $i = 0$, namely the $m = \lfloor (d-1)/2 \rfloor$ pairwise disjoint weight-$2$ boundary faces $f_{0,2k} = \{(0, 2k-1), (0, 2k)\}$, and conversely every sum of these lies in row $0$. (`P16` checks each step exactly over $\mathbb{F}_2$ for $2 \le d \le 9$, including $\dim(\mathcal{S}_Z \cap \mathbb{F}_2^{\text{row } 0}) = m$.) Summing over all $2^m$ subsets of these $m$ disjoint pairs gives $(\cos^2 2\theta - \sin^2 2\theta)^m = (\cos 4\theta)^m$, while the remaining $d - 2m \in \{1, 2\}$ sites of $\ell_X$ contribute $(\cos 2\theta)^{d - 2m}$.

**Part 3.** Because $p(s)^2 - \Delta(s)^2 = 4|A_{s,0}|^2 |A_{s,1}|^2$, Parseval's identity on $\mathbb{F}_2^{F_X}$ immediately gives $\sum_s 4|A_{s,0}|^2 |A_{s,1}|^2 = 2^{-|F_X|} \sum_\alpha (\widehat{p}(\alpha)^2 - \widehat{\Delta}(\alpha)^2)$. Since $r(s) \in [0, 1]$, we have $r(s)^2 \le r(s)$ pointwise and $(\mathbb{E}_p[r(s)])^2 \le \mathbb{E}_p[r(s)^2]$ by Cauchy–Schwarz; substituting $\mathbb{E}_p[r(s)] = 2P(d,\theta) - 1$ gives the sandwich.

**Part 4.** For each $q \in V$, if $(E_\mu(s) \triangle g)_q = 0$ then $\eta_q(E_\mu(s))\sigma_q(\tau) = +1$ and $\frac{1}{2}(e^{i\theta} + e^{-i\theta}) = \cos\theta$; if $(E_\mu(s) \triangle g)_q = 1$ then $\eta_q(E_\mu(s))\sigma_q(\tau) = -1$ and $\frac{1}{2}(e^{i\theta} - e^{-i\theta}) = i\sin\theta$. Multiplying over $q \in V$, factoring out $e^{i\theta} / 2$ per qubit, and summing over $\tau \in \{\pm 1\}^{F_Z}$ (which is in bijection with $\mathcal{S}_Z$ since the $Z$-face generators are linearly independent) yields the stated identity. $\blacksquare$

---

## 4. Theorem 3: Coherent Cylinder-Resummation Lemma, Universal Near-$\pi/4$ Ceiling, and Phase-Blind Ising Bound

### Theorem 3
For every $d \ge 2$ and every $\theta \in (0, \pi/4)$:

1. **Exact Coherent Cylinder-Resummation Lemma:** Let $\hat{\mu} : \{0, 1\}^{F_X} \to \{0, 1\}$ be any Pauli decoder, with failure set $\mathcal{B} := \{E \subset V : \mu(E) \ne \hat{\mu}(\partial E)\}$. For **any** disjoint union of cylinder sets $\mathcal{B}' = \bigsqcup_{\alpha \in \mathcal{L}} \{E \subset V : E \cap S_\alpha = A_\alpha\}$ satisfying $\mathcal{B} \subset \mathcal{B}'$,
   $$
   \sqrt{1 - P(d, \theta)} \le \sqrt{1 - P_{\hat{\mu}}(d, \theta)} \le \sum_{\alpha \in \mathcal{L}} (\cos\theta)^{|S_\alpha| - |A_\alpha|} (\sin\theta)^{|A_\alpha|}.
   $$
   In particular, taking $\hat{\mu}$ to be minimum-weight decoding and $t := \lceil d/2 \rceil$,
   $$
   \sqrt{1 - P(d, \theta)} \le \sum_{j = t}^{d^2} \binom{j - 1}{t - 1} (\cos\theta)^{j - t} (\sin\theta)^t \le \binom{d^2}{t} (\sin\theta)^t \le (2 e d \sin\theta)^{d/2}.
   $$
   Consequently, $\lim_{d\to\infty} P(d, \theta_d) = 1$ for every sequence with $2 e d \sin\theta_d \le \rho < 1$. *(Revision 3.)* This limit is not new: Tamiya–Koashi, arXiv:2609.20708, Theorem 1 (with Eq. (66) for the rotated surface code) gives $1 - P(d,\theta) \le d^2 e^{-bd}$, $b > 0$, at every angle with $\tan 2\theta < \delta_{\mathrm{th}} = 1/(e(6e+7))$, a constant independent of $d$. That is stronger, since it covers fixed angles and not only $\theta_d = O(1/d)$. What we claim here is the cylinder lemma for an arbitrary Pauli decoder and the explicit inequality above at each finite $d$. At small $d$ that inequality is informative at some angles above $\delta_{\mathrm{th}}$, for example $d = 3$, $\theta = \arctan(40/399)$ (`P20`).

2. **Exact Phase-Blind Ising Bound and Where It Becomes Trivial (conclusion corrected in Revision 2; the bound and an exponential lower bound on $Z^{(1)}_{\mathrm{Ising}}$ are in Tamiya–Koashi, arXiv:2609.20708, Sec. VI.1, Eqs. (84)–(88), credited in Revision 3):** Define the phase-blind sums $B_{s,\mu}(d,\theta) := \sum_{E \in \mathcal{C}_{s,\mu}} (\cos\theta)^{N-|E|} (\sin\theta)^{|E|} \ge |A_{s,\mu}(d,\theta)|$, and let $Z_{\mathrm{Ising}}^{(0)}(x) := \sum_{D \in \mathcal{S}_Z} x^{|D|}$ and $Z_{\mathrm{Ising}}^{(1)}(x) := \sum_{D \in \ell_Z \triangle \mathcal{S}_Z} x^{|D|}$. Then
   $$
   1 - P(d, \theta) \le \sum_s |A_{s,0}| \, |A_{s,1}| \le \sum_s B_{s,0} B_{s,1} = \frac{1}{2} Z_{\mathrm{Ising}}^{(1)}(\sin 2\theta),
   $$
   and
   $$
   \sum_{s, \mu} B_{s, \mu}(d, \theta)^2 = Z_{\mathrm{Ising}}^{(0)}(\sin 2\theta) \ge \bigl(1 + \sin^4(2\theta)\bigr)^{\lfloor d/2 \rfloor^2}.
   $$
   Moreover, for every $x \in [0, 1]$, with $M'_d := \lfloor d/2 \rfloor (\lfloor d/2 \rfloor - 1)$,
   $$
   Z_{\mathrm{Ising}}^{(1)}(x) \ge x^d (1 + x^4)^{M'_d}.
   $
   (Tamiya–Koashi, Eq. (88), give the stronger $Z_{\mathrm{Ising}}^{(1)}(x) \ge x^d \prod_{f \in F_Z} (1 + x^{|f|}) \ge x^d (1 + x^4)^{|F_Z|}$; we keep our weaker bound only because the worked examples below were computed with it.)
   Consequently, for every fixed $\theta \in (0, \pi/4)$ there is $d_0(\theta)$ such that $\frac{1}{2} Z_{\mathrm{Ising}}^{(1)}(\sin 2\theta) \ge \frac{1}{2}$ for all $d \ge d_0(\theta)$; for these $d$ the phase-blind bound is no better than the trivial bound $1 - P \le \frac{1}{2}$. For example, at $\theta = \arctan(5/12)$ the displayed lower bound gives $d_0 \le 10$, and at $\theta = \arctan(3/4)$ exact evaluation gives $\frac{1}{2} Z^{(1)}_{\mathrm{Ising}} \ge \frac{1}{2}$ already at $d = 4$. This conclusion is limited to this particular bound. It does not show that every argument which discards stabilizer phases must fail, and the divergence of $\sum_{s,\mu} B_{s,\mu}^2$ is kept only as an identity, not as evidence for a no-go. (The first version drew a general no-go from that divergence; Revision 2 withdraws it.)

3. **Exact Universal Near-$\pi/4$ Fidelity Ceiling:**
   $$
   P(d, \theta) \le \frac{1}{2} + d^2 \sin\!\left(\frac{\pi}{4} - \theta\right) \qquad \forall d \ge 2,\ \forall \theta \in (0, \pi/4).
   $$
   In particular, for any sequence $\theta_d \uparrow \pi/4$ with $d^2(\frac{\pi}{4} - \theta_d) \to 0$, $\lim_{d\to\infty} P(d, \theta_d) = \frac{1}{2}$.

### Proof of Theorem 3
**Part 1.** For each $s \in \{0, 1\}^{F_X}$, choose $E_0(s) \in \mathcal{C}_{s,0}$ and define the unit vector $|s, -\rangle := Z_{E_0(s)} Z_L^{\hat{\mu}(s)} |\bar{-}\rangle$. These vectors are pairwise orthogonal across $s$ (since $\Pi_s |s, -\rangle = |s, -\rangle$), and $\langle s, - | U_\theta | \bar{+} \rangle = A_{s, 1 - \hat{\mu}(s)}(d, \theta)$. Letting $\mathcal{P}_{\mathrm{fail}} := \sum_s |s, -\rangle \langle s, -|$ (an orthogonal projection, $\|\mathcal{P}_{\mathrm{fail}}\|_{\mathrm{op}} = 1$), we have
$$
1 - P(d, \theta) \le 1 - P_{\hat{\mu}}(d, \theta) = \sum_s |A_{s, 1 - \hat{\mu}(s)}(d, \theta)|^2 = \bigl\| \mathcal{P}_{\mathrm{fail}} U_\theta |\bar{+}\rangle \bigr\|_2^2.
$$
For any $E \notin \mathcal{B}$, $\mu(E) = \hat{\mu}(\partial E)$, so $Z_E |\bar{+}\rangle = Z_{E_0(\partial E)} Z_L^{\hat{\mu}(\partial E)} |\bar{+}\rangle \perp |s, -\rangle$ for all $s$; thus $\mathcal{P}_{\mathrm{fail}} Z_E |\bar{+}\rangle = 0$. Hence for any superset $\mathcal{B}' = \bigsqcup_{\alpha \in \mathcal{L}} \mathcal{C}_\alpha \supset \mathcal{B}$ of disjoint cylinders $\mathcal{C}_\alpha = \{E : E \cap S_\alpha = A_\alpha\}$,
$$
\mathcal{P}_{\mathrm{fail}} U_\theta |\bar{+}\rangle = \mathcal{P}_{\mathrm{fail}} \sum_{\alpha \in \mathcal{L}} V_\alpha |\bar{+}\rangle, \qquad V_\alpha := \sum_{E \in \mathcal{C}_\alpha} c^{N-|E|} (is)^{|E|} Z_E = c^{|S_\alpha| - |A_\alpha|} (is)^{|A_\alpha|} Z_{A_\alpha} \prod_{q \in V \setminus S_\alpha} e^{i\theta Z_q}.
$$
Since $Z_{A_\alpha} \prod_{q \notin S_\alpha} e^{i\theta Z_q}$ is unitary, $\|V_\alpha\|_{\mathrm{op}} = c^{|S_\alpha| - |A_\alpha|} s^{|A_\alpha|}$, and the Hilbert-space triangle inequality yields $\sqrt{1 - P_{\hat{\mu}}} \le \sum_\alpha c^{|S_\alpha|-|A_\alpha|} s^{|A_\alpha|}$.

For minimum-weight decoding, by Theorem 1(1) every non-trivial logical $Z$-operator has weight $\ge d$, so every $E$ with $|E| < t = \lceil d/2 \rceil$ is uniquely decoded to its true class; thus $\mathcal{B} \subset \{E : |E| \ge t\}$. Ordering $V = \{q_1, \dots, q_{d^2}\}$ and partitioning $\{E : |E| \ge t\}$ disjointly by the index $j \in \{t, \dots, d^2\}$ of the $t$-th element of $E$ and the subset $A \subset \{q_1, \dots, q_{j-1}\}$ of size $t - 1$ gives $\binom{j-1}{t-1}$ cylinders with $|S| = j$ and $|A| = t$. Using $c^{j-t} \le 1$, $\sum_{j=t}^{d^2} \binom{j-1}{t-1} = \binom{d^2}{t}$, and $\binom{n}{t} \le (en/t)^t$ with $t \ge d/2$ yields the stated bound.

**Part 2.** Since $\min(a, b) \le \sqrt{ab}$ for $a, b \ge 0$, $1 - P \le \sum_s |A_{s,0}| |A_{s,1}| \le \sum_s B_{s,0} B_{s,1}$. Expanding $\sum_s B_{s,0} B_{s,1}$ and substituting $D = E \triangle E' \in \ell_Z \triangle \mathcal{S}_Z$, the sum over $E$ with $\mu(E) = 0$ is half the unrestricted sum over all $E \subset V$ (as $E \mapsto E \triangle D$ swaps $\mu = 0$ and $\mu = 1$); on each qubit $q \notin D$ the factor is $c^2 + s^2 = 1$, and on each $q \in D$ the factor is $2cs = \sin 2\theta$. Hence $\sum_s B_{s,0} B_{s,1} = \frac{1}{2} Z_{\mathrm{Ising}}^{(1)}(\sin 2\theta)$. Similarly, $\sum_{s,\mu} B_{s,\mu}^2$ sums over all $(E, E')$ with $D = E \triangle E' \in \mathcal{S}_Z$, giving $Z_{\mathrm{Ising}}^{(0)}(\sin 2\theta)$.

To lower-bound $Z_{\mathrm{Ising}}^{(0)}(x)$, select the bulk $Z$-faces $f_{ij}$ with both $i$ and $j$ odd ($1 \le i, j \le d-1$). There are $\lfloor d/2 \rfloor$ odd integers in $\{1, \dots, d-1\}$, giving $M_d := \lfloor d/2 \rfloor^2$ weight-$4$ faces. Any two distinct such faces differ by at least $2$ in $i$ or $j$, so their $2 \times 2$ supports are pairwise disjoint. Summing $x^{|D|}$ over the $2^{M_d}$ subsets of these $M_d$ disjoint faces gives $Z_{\mathrm{Ising}}^{(0)}(x) \ge (1 + x^4)^{M_d}$.

*Direct lower bound on $Z^{(1)}_{\mathrm{Ising}}$ (added in Revision 2).* Among the odd–odd bulk faces, keep those with $j \ge 3$: there are $\lfloor d/2 \rfloor$ choices of $i$ and $\lfloor d/2 \rfloor - 1$ choices of $j$, giving $M'_d$ pairwise disjoint weight-$4$ faces, each contained in columns $j-1, j \ge 2$ and hence disjoint from $\ell_Z$ (column $0$). For each subset $T$ of them, $D_T := \ell_Z \oplus \bigoplus_{f \in T} f \in \ell_Z \triangle \mathcal{S}_Z$ has $|D_T| = d + 4|T|$, and distinct $T$ give distinct $D_T$. Dropping all other (nonnegative) terms gives $Z^{(1)}_{\mathrm{Ising}}(x) \ge \sum_T x^{d + 4|T|} = x^d (1 + x^4)^{M'_d}$. For fixed $x = \sin 2\theta \in (0, 1)$, $\log[x^d (1+x^4)^{M'_d}] = d \log x + M'_d \log(1 + x^4)$ grows quadratically in $d$, which gives $d_0(\theta)$. More precisely, with $k = \lfloor d/2 \rfloor$ and the parity of $d$ fixed, raising $k$ by one changes the logarithm by $2 \log x + 2k \log(1 + x^4)$, which is $\ge 0$ once $x (1 + x^4)^k \ge 1$. At $x = \sin(2\arctan\frac{5}{12}) = \frac{120}{169}$ this holds for $k \ge 5$, and the bound is $\ge 1$ at $d = 10$ and $d = 11$, so $d_0 \le 10$ (`P17`). The bound is not informative at every $d$: at $\theta = \arctan(40/399)$ exact evaluation gives $\frac{1}{2} Z^{(1)}_{\mathrm{Ising}} < \frac{1}{2}$ for $d = 2, \dots, 5$, even though $\sum_{s,\mu} B^2_{s,\mu} > 1$ (`N14`, `N15`).

**Part 3 (proof repaired in Revision 3).** Let $\Pi_s$ be the projector onto the joint eigenspace of the $X$-stabilizers with $X_f = (-1)^{s_f}$ for $f \in F_X$; the $\Pi_s$ are pairwise orthogonal and sum to $I$. Since $X_L$ commutes with every $X_f$, $\Pi_s X_L \Pi_s = X_L \Pi_s$. For any Pauli decoder $\hat{\mu}$, define
$
O_{\hat{\mu}} := \sum_s (-1)^{\hat{\mu}(s)} \Pi_s X_L \Pi_s = X_L \sum_s (-1)^{\hat{\mu}(s)} \Pi_s .
$
It is Hermitian, and $O_{\hat{\mu}}^2 = \sum_s \Pi_s = I$, so its eigenvalues are $\pm 1$ and $\|O_{\hat{\mu}}\|_{\mathrm{op}} = 1$. For each $s$ fix $E_0(s) \in \mathcal{C}_{s,0}$ and write $|s, \pm\rangle := Z_{E_0(s)} |\bar{\pm}\rangle$. Then $U_\theta |\bar{+}\rangle = \sum_s (A_{s,0} |s, +\rangle + A_{s,1} |s, -\rangle)$ and $\Pi_s U_\theta |\bar{+}\rangle = A_{s,0} |s, +\rangle + A_{s,1} |s, -\rangle$. Because $\mu(E_0(s)) = |E_0(s) \cap \ell_X| \equiv 0$, $X_L$ commutes with $Z_{E_0(s)}$, so $X_L |s, \pm\rangle = \pm |s, \pm\rangle$. Hence
$
\operatorname{Tr}\bigl(O_{\hat{\mu}} \mathcal{E}_\theta(|\bar{+}\rangle\langle\bar{+}|)\bigr) = \sum_s (-1)^{\hat{\mu}(s)} \bigl(|A_{s,0}|^2 - |A_{s,1}|^2\bigr) = \sum_s (-1)^{\hat{\mu}(s)} \Delta_\theta(s),
$
where $\mathcal{E}_\theta(\rho) := U_\theta \rho U_\theta^\dagger = \bigotimes_{q \in V} \mathcal{E}_{\theta, q}(\rho)$, and the maximum over $\hat{\mu}$ is $\sum_s |\Delta_\theta(s)| = 2P(d,\theta) - 1$. (The first version used $\sum_s (-1)^{\hat{\mu}(s)} Z_{E_0(s)} \Pi_s X_L \Pi_s Z_{E_0(s)}$. Since $Z_{E_0(s)} \Pi_s Z_{E_0(s)} = \Pi_0$, every term of that sum acts on the zero-syndrome space, so it has neither norm $1$ nor the stated trace; see `N17`. The repair follows the maintainer's suggestion. `P21` checks the corrected observable exactly for $d = 2, 3$.) By Theorem 1(4), $\Delta_{\pi/4}(s) = 0$ for every $s$, so $\operatorname{Tr}(O_{\hat{\mu}} \mathcal{E}_{\pi/4}(|\bar{+}\rangle\langle\bar{+}|)) = 0$. Therefore
$$
2P(d, \theta) - 1 = \max_{\hat{\mu}} \operatorname{Tr}\bigl(O_{\hat{\mu}} (\mathcal{E}_\theta - \mathcal{E}_{\pi/4})(|\bar{+}\rangle\langle\bar{+}|)\bigr) \le \|\mathcal{E}_\theta - \mathcal{E}_{\pi/4}\|_\diamond \le \sum_{q \in V} \|\mathcal{E}_{\theta, q} - \mathcal{E}_{\pi/4, q}\|_\diamond = 2 d^2 \sin\!\left(\frac{\pi}{4} - \theta\right),
$$
using subadditivity of the diamond norm under tensor products and $\|e^{i\delta Z}(\cdot)e^{-i\delta Z} - \mathcal{I}\|_\diamond = 2|\sin\delta|$ for $\delta = \theta - \pi/4$. Dividing by $2$ gives $P(d, \theta) \le \frac{1}{2} + d^2 \sin(\frac{\pi}{4} - \theta)$. $\blacksquare$

---

## 5. Theorem 4: Exact $d = 2$ Closed Form, Exact Rational Certificates for $d = 2, 3, 4$, Non-Monotonicity, and Coherent-vs-Incoherent Crossover

### Theorem 4
1. **Exact $d = 2$ closed form (all $\theta \in [0, \pi/2]$):** For $d = 2$ ($N = 4$, $|F_X| = 2$, $|F_Z| = 1$), the exact amplitudes are
   $$
   A_{00,0} = c^4 + s^4, \quad A_{00,1} = -2c^2 s^2, \quad A_{01,0} = A_{01,1} = A_{10,0} = A_{10,1} = i cs(c^2 - s^2), \quad A_{11,0} = A_{11,1} = -2c^2 s^2,
   $$
   and the optimal Pauli fidelity coincides identically with the Pauli-twirled incoherent fidelity $P_{\mathrm{inc}}(2, \sin^2\theta)$:
   $$
   P(2, \theta) = \frac{1 + \cos^2(2\theta)}{2} = \frac{3 + \cos(4\theta)}{4} = P_{\mathrm{inc}}(2, \sin^2\theta).
   $$

2. **Rigorous pure-rational non-monotonicity in $\theta$ and $d$:** Evaluating at Pythagorean rational angles $(\cos\theta, \sin\theta) = (\frac{u^2 - v^2}{u^2 + v^2}, \frac{2uv}{u^2 + v^2})$ yields exact rational fidelities proving:
   - **Non-monotonicity in $\theta$ at $d = 3$:**
     $$
     P\!\left(3, \arctan\frac{5}{12}\right) < P\!\left(3, \arctan\frac{8}{15}\right) < P\!\left(3, \arctan\frac{28}{45}\right) > P\!\left(3, \arctan\frac{3}{4}\right) > P\!\left(3, \frac{\pi}{4}\right) = \frac{1}{2}.
     $$
   - **Non-monotonicity in $d$ at fixed $\theta = \arctan(5/12)$:**
     $$
     P\!\left(2, \arctan\frac{5}{12}\right) = \frac{21361}{28561} > P\!\left(3, \arctan\frac{5}{12}\right).
     $$

3. **Rigorous pure-rational coherent-vs-incoherent crossover:** Comparing $P(d, \theta)$ against the Pauli-twirled i.i.d. $Z$-flip fidelity $P_{\mathrm{inc}}(d, \sin^2\theta)$:
   $$
   P\!\left(3, \arctan\frac{5}{12}\right) < P_{\mathrm{inc}}\!\left(3, \frac{25}{169}\right), \qquad
   P\!\left(3, \arctan\frac{3}{4}\right) > P_{\mathrm{inc}}\!\left(3, \frac{9}{25}\right), \qquad
   P\!\left(4, \arctan\frac{3}{4}\right) > P_{\mathrm{inc}}\!\left(4, \frac{9}{25}\right).
   $$
   Hence neither $P(d, \theta) \le P_{\mathrm{inc}}(d, \sin^2\theta)$ nor $P(d, \theta) \ge P_{\mathrm{inc}}(d, \sin^2\theta)$ holds universally.

### Proof of Theorem 4
**Part 1.** For $d = 2$, $F_X = \{f_{1,0}, f_{1,2}\}$ with $f_{1,0} = \{(0,0), (1,0)\}$ and $f_{1,2} = \{(0,1), (1,1)\}$, $F_Z = \{f_{1,1} = V\}$, and $\ell_X = \{(0,0), (0,1)\}$. Direct enumeration of the $16$ subsets $E \subset V$ grouped by $(\partial E, \mu(E))$ gives the eight amplitudes above. On $s = 00$, $|A_{00,0}|^2 - |A_{00,1}|^2 = (c^4 + s^4)^2 - 4c^4 s^4 = (c^4 - s^4)^2 = (c^2 - s^2)^2 = \cos^2(2\theta) \ge 0$, while on $s \in \{01, 10, 11\}$, $|A_{s,0}| = |A_{s,1}|$. Thus $P(2, \theta) = \frac{1}{2}(1 + \cos^2 2\theta)$. For incoherent i.i.d. $Z$-noise with $p = s^2, q = c^2$, $p_{00,0} = q^2 + p^2 = c^4 + s^4$ and $p_{00,1} = 2qp = 2c^2 s^2$ (giving $|p_{00,0} - p_{00,1}| = (c^2 - s^2)^2 = \cos^2 2\theta$), while $p_{s,0} = p_{s,1}$ for $s \in \{01, 10, 11\}$, giving $P_{\mathrm{inc}}(2, s^2) = \frac{1}{2}(1 + \cos^2 2\theta)$.

**Parts 2–3.** At any Pythagorean pair $(u, v)$ with $0 < v < u$ and $v/u < \sqrt{2} - 1$, both $c = \frac{u^2 - v^2}{u^2 + v^2}$ and $s = \frac{2uv}{u^2 + v^2}$ are exact rationals in $(0, 1)$ with $c^2 + s^2 = 1$ and $0 < \theta < \pi/4$. The exact amplitudes $A_{s,\mu}(d, \theta) \in \mathbb{Q}[i]$ and incoherent probabilities $p^{\mathrm{inc}}_{s,\mu} \in \mathbb{Q}$ are computed by exact convolution over the syndrome group in `verify_certificate.py` (`P13`, `P14`, `N6`–`N9`), certifying all stated strict inequalities in pure `fractions.Fraction` arithmetic. $\blacksquare$

---

## 6. Theorem 5: Optimal CPTP Recovery Dichotomy (Even vs. Odd $d$) and Quantitative Coherent-Information Equivalence

### Theorem 5
Let $P_{\mathrm{opt\ CPTP}}(d, \theta)$ denote the maximum entanglement fidelity over all syndrome-conditioned CPTP quantum recovery channels $\{\mathcal{R}_s\}_{s \in \{0,1\}^{F_X}}$. For every $\theta \in (0, \pi/4)$:

1. **Exact even–odd recovery dichotomy (due to Eriksson, Theorem 2.1, and Dai et al., Eqs. (25)–(26), (30), (37)–(38); re-derived here):**
   - For every **even** $d \ge 2$, optimal Pauli recovery is globally optimal over all quantum recoveries:
     $$
     P_{\mathrm{opt\ CPTP}}(d, \theta) = P(d, \theta).
     $$
   - For every **odd** $d \ge 3$, a syndrome-conditioned unitary recovery $U_s = e^{-i\phi_s Z_L}$ achieves unit fidelity:
     $$
     P_{\mathrm{opt\ CPTP}}(d, \theta) = 1,
     $$
     whereas optimal Pauli recovery satisfies $P(d, \theta) \le 1$, with strict gap $P(d, \theta) < 1$ whenever $A_{s,0} A_{s,1} \ne 0$ for some $s$ (certified whenever $d^2 \sin(\frac{\pi}{4} - \theta) < \frac{1}{2}$ by Theorem 3(3), and explicitly at $d = 3$ in Theorem 4).

2. **Quantitative coherent-information sandwich for even $d$ (closely related to Dai et al., Eqs. (32)–(34)):** For every even $d \ge 2$, let $q_s := \frac{|A_{s,0} + A_{s,1}|^2}{2 p(s)} \in [0, 1]$ (for $p(s) > 0$) be the conditional logical eigenvalue probability, and let $I_c(d, \theta) := \sum_{s:\ p(s) > 0} p(s) h_2(q_s)$ be the syndrome-averaged coherent information (with $h_2(q) := -q \ln q - (1-q) \ln(1-q)$). Then $4 q_s (1 - q_s) = r(s)^2 = \Delta(s)^2 / p(s)^2$ for every $s$ with $p(s) > 0$, and
   $$
   \bigl(2 P(d, \theta) - 1\bigr)^2 \le \frac{I_c(d, \theta)}{\ln 2} \le 2 P(d, \theta) - 1.
   $$
   In particular, for even $d$, $\lim_{d\to\infty} P(d, \theta) = 1$ if and only if $\lim_{d\to\infty} I_c(d, \theta) = \ln 2$.

### Proof of Theorem 5
**Part 1.** Prepare the maximally entangled state $|\Phi^+\rangle = \frac{1}{\sqrt{2}}(|\bar{0}\rangle_L |0\rangle_R + |\bar{1}\rangle_L |1\rangle_R)$ between the logical qubit $L$ and a reference qubit $R$. After $U_\theta$ and syndrome measurement $s$, up to the known Pauli frame $Z_{E_0(s)}$ the unnormalized post-measurement state is $|\Psi_s\rangle = (K_s \otimes I_R)|\Phi^+\rangle$, where $K_s = A_{s,0} I_L + A_{s,1} Z_L = \mathrm{diag}(A_{s,0} + A_{s,1}, A_{s,0} - A_{s,1})$.

For any CPTP recovery $\mathcal{R}_s(\cdot) = \sum_j M_j (\cdot) M_j^\dagger$ ($\sum_j M_j^\dagger M_j = I_L$), the entanglement fidelity contribution is
$$
F_e(\mathcal{R}_s, K_s) = \sum_j \bigl|\langle \Phi^+ | (M_j K_s \otimes I_R) | \Phi^+ \rangle\bigr|^2 = \frac{1}{4} \sum_j |\operatorname{Tr}(M_j K_s)|^2.
$$
Writing the polar decomposition $K_s = W_s |K_s|$ ($W_s$ unitary, $|K_s| \ge 0$) and applying Cauchy–Schwarz to $\operatorname{Tr}(M_j W_s |K_s|^{1/2} \cdot |K_s|^{1/2})$:
$$
\sum_j |\operatorname{Tr}(M_j K_s)|^2 \le \sum_j \operatorname{Tr}(M_j W_s |K_s| W_s^\dagger M_j^\dagger) \, \operatorname{Tr}(|K_s|) = \operatorname{Tr}\!\left(\Bigl(\sum_j M_j^\dagger M_j\Bigr) W_s |K_s| W_s^\dagger\right) \operatorname{Tr}(|K_s|) = \|K_s\|_1^2,
$$
with equality attained by the single unitary recovery $M_1 = W_s^\dagger$. Thus $\max_{\mathcal{R}_s} F_e(\mathcal{R}_s, K_s) = \frac{1}{4} \|K_s\|_1^2 = \frac{1}{4}(\sigma_1 + \sigma_2)^2$, where $\sigma_1 = |A_{s,0} + A_{s,1}|$ and $\sigma_2 = |A_{s,0} - A_{s,1}|$.

- *Even $d$:* By Theorem 1(2), $A_{s,0} = i^{|E_0|} r_0$ and $A_{s,1} = i^{|E_0|} r_1$ with $r_0, r_1 \in \mathbb{R}$, so $\sigma_1 = |r_0 + r_1|$ and $\sigma_2 = |r_0 - r_1|$, hence $\sigma_1 + \sigma_2 = 2\max(|r_0|, |r_1|) = 2\max(|A_{s,0}|, |A_{s,1}|)$ and $\frac{1}{4}(\sigma_1 + \sigma_2)^2 = \max(|A_{s,0}|^2, |A_{s,1}|^2)$. Summing over $s$ gives $P_{\mathrm{opt\ CPTP}}(d, \theta) = P(d, \theta)$.
- *Odd $d$:* By Theorem 1(2), $A_{s,0} = i^{|E_0|} r_0$ and $A_{s,1} = i^{|E_0|+1} r_1$ with $r_0, r_1 \in \mathbb{R}$, so $\sigma_1 = \sigma_2 = \sqrt{r_0^2 + r_1^2} = \sqrt{p(s)}$, giving $\frac{1}{4}(\sigma_1 + \sigma_2)^2 = p(s)$ (attained by $W_s^\dagger = e^{-i\phi_s Z_L}$ with $\tan\phi_s = r_1 / r_0$). Summing over $s$ gives $P_{\mathrm{opt\ CPTP}}(d, \theta) = 1$. On the other hand, $P(d, \theta) = 1$ holds if and only if $A_{s,0}(d,\theta) A_{s,1}(d,\theta) = 0$ for every $s \in \{0, 1\}^{F_X}$, so any syndrome with $A_{s,0} A_{s,1} \ne 0$ yields a strict gap $P(d, \theta) < 1 = P_{\mathrm{opt\ CPTP}}(d, \theta)$ (certified explicitly at $d = 3$ in `N2` and for all $d$ with $d^2 \sin(\frac{\pi}{4} - \theta) < \frac{1}{2}$ by Theorem 3(3)).

**Part 2.** For even $d$, $A_{s,0} = i^{|E_0|} r_0$ and $A_{s,1} = i^{|E_0|} r_1$ with $r_0, r_1 \in \mathbb{R}$. Conditioned on syndrome $s$ (with $p(s) = r_0^2 + r_1^2 > 0$), the normalized joint state $|\widehat{\Psi}_s\rangle = p(s)^{-1/2}(K_s \otimes I_R)|\Phi^+\rangle$ is pure, so its joint entropy vanishes ($S(\rho_{LR,s}) = 0$) and the reduced logical state $\rho_{L,s} = \operatorname{Tr}_R |\widehat{\Psi}_s\rangle\langle\widehat{\Psi}_s| = \mathrm{diag}(q_s, 1 - q_s)$ has eigenvalues $q_s = \frac{(r_0 + r_1)^2}{2(r_0^2 + r_1^2)}$ and $1 - q_s = \frac{(r_0 - r_1)^2}{2(r_0^2 + r_1^2)}$. Hence the conditional coherent information is $I_c(s) = S(\rho_{L,s}) - S(\rho_{LR,s}) = h_2(q_s)$, and
$$
4 q_s (1 - q_s) = \frac{(r_0 + r_1)^2 (r_0 - r_1)^2}{(r_0^2 + r_1^2)^2} = \frac{(r_0^2 - r_1^2)^2}{(r_0^2 + r_1^2)^2} = \frac{\Delta(s)^2}{p(s)^2} = r(s)^2.
$$
Now use the elementary binary-entropy bounds valid for all $q \in [0, 1]$:
$$
4 q (1 - q) \le \frac{h_2(q)}{\ln 2} \le 2\sqrt{q(1 - q)}.
$$
*Proof of both bounds:* Both sides vanish at $q \in \{0, 1\}$, equal $1$ at $q = 1/2$, and are symmetric under $q \leftrightarrow 1 - q$. For $g_1(q) := h_2(q) - (4 \ln 2) q(1-q)$, $g_1''(q) = -\frac{1}{q(1-q)} + 8 \ln 2$ changes sign at most once on $(0, 1/2)$ with $g_1(0) = g_1(1/2) = 0$, $g_1'(0^+) = +\infty$, and $g_1'(1/2) = 0$, so $g_1(q) \ge 0$ on $[0, 1]$. For $g_2(q) := (2\ln 2)\sqrt{q(1-q)} - h_2(q)$, on $(0, 1/2)$ we have $g_2'(q) = (\ln 2)\frac{1-2q}{\sqrt{q(1-q)}} - \ln\frac{1-q}{q}$; setting $q = \frac{1}{1 + e^{2u}}$ ($u > 0$, so $1 - 2q = \tanh u$, $\sqrt{q(1-q)} = \frac{1}{2\cosh u}$, $\ln\frac{1-q}{q} = 2u$) gives $g_2'(q) = 2(\ln 2)\sinh u - 2u$. Since $\phi(u) := (\ln 2)\sinh u - u$ is strictly convex on $(0, \infty)$ with $\phi(0) = 0$, $\phi'(0) = \ln 2 - 1 < 0$, and $\phi(u) \to +\infty$ as $u \to \infty$, $\phi$ has a unique zero $u_* > 0$: $g_2'(q) < 0$ on $(q_*, 1/2)$ and $g_2'(q) > 0$ on $(0, q_*)$. Since $g_2(0) = g_2(1/2) = 0$, $g_2(q) \ge 0$ on $[0, 1]$.

Substituting $4q_s(1 - q_s) = r(s)^2$ and $2\sqrt{q_s(1 - q_s)} = r(s)$ and averaging over $p(s)$ yields
$$
\mathbb{E}_p[r(s)^2] \le \frac{I_c(d, \theta)}{\ln 2} \le \mathbb{E}_p[r(s)] = 2P(d, \theta) - 1.
$$
By Cauchy–Schwarz, $\mathbb{E}_p[r(s)^2] \ge (\mathbb{E}_p[r(s)])^2 = (2P(d, \theta) - 1)^2$, completing the proof. $\blacksquare$

---

## 7. Verification Summary and Open Gap

All algebraic, symplectic, Walsh–Hadamard, Ising, cylinder-resummation, near-$\pi/4$, exact $d = 2, 3, 4$, non-monotonicity, coherent-vs-incoherent, and optimal-recovery identities above are checked at the stated finite sizes and rational angles in exact rational arithmetic (`fractions.Fraction`, no floats, no `math` imports) by `verify_certificate.py`. After Revision 3 it passes **21/21 positive checks** and **17/17 negative controls** (`ALL_CHECKS_PASSED`) under `GOMAXPROCS=1 python3 verify_certificate.py`, and exits with code `2` under `python3 -O`. The new checks are `P16` (repaired Theorem 2(2) argument, exact $\mathbb{F}_2$ ranks for $2 \le d \le 9$), `P17` (direct lower bound on $Z^{(1)}_{\mathrm{Ising}}$), `P18` (exact translations used in the attributions), and the negative controls `N13`–`N15`, which reject the superseded no-cancellation step and the superseded no-go inference. Revision 3 adds `P19` (Tamiya–Koashi Lemma 5 as published, and its conjugated form reproducing all four identities of Theorem 2(1)), `P20` (the constants of Tamiya–Koashi Theorem 1 for this code, the $d = 3$ example where their hypothesis fails but Theorem 3(1) is informative, and their Eq. (88) against exact $Z^{(1)}_{\mathrm{Ising}}$), `P21` (the repaired observable of Theorem 3(3)), and the negative controls `N16` (the unconjugated combination is not $\widehat{p}$) and `N17` (the superseded Theorem 3(3) observable has norm $2^{|F_X|}$ and the wrong expectation value).

**What remains open.** By Tamiya–Koashi (arXiv:2609.20708, Theorem 1 and Eq. (66)), $\lim_{d\to\infty} P(d, \theta) = 1$ already holds at every fixed angle with $\tan 2\theta < \delta_{\mathrm{th}} = 1/(e(6e+7))$. Establishing (or disproving) $\lim_{d\to\infty} P(d, \theta) = 1$ for every fixed $\theta \in (0, \pi/4)$—and in particular the Milestone $\theta \in [0.15\pi, \pi/4)$—requires controlling the non-perturbative infrared behavior of the outcome-weighted disordered class-D Majorana / complex-coupling Ising ensemble beyond weak coupling, where small-angle cluster expansions do not apply and the phase-blind bound of Theorem 3(2) becomes trivial for large $d$ (Theorem 3(2) says nothing about other phase-dropping arguments).
