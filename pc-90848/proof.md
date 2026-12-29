# PC-90848: Exact Spectral-Operator Structure, Classical Markov Gap, Single-Bond Bounce Anomaly, and Conditional Reduction for Quantum Chaos on the Complete Graph $K_V$

**Problem.** Physics Commons `PC-90848` (Issue `#6891`): *Quantum chaos on the complete graph: prove or disprove that the spectrum of a single large graph with Kirchhoff vertex conditions has GOE level statistics.*

**Status.** Partial progress: five unconditional theorems (Theorems 1–5) proved directly on the Kirchhoff quantum graph $H_{V,\ell}$ on $K_V$ ($V \ge 4$, $B = V(V-1)/2$, admissible $\ell \in [1,2]^B$), together with a conditional reduction (Theorem 6) that states the remaining analytic hypotheses for the full Task and the Milestone. The finite-dimensional algebraic, spectral, combinatorial and rational-inequality steps are checked in exact rational arithmetic (`fractions.Fraction`, no floating-point operations) in `verify_certificate.py` (20/20 positive checks, 16/16 negative controls, `ALL_CHECKS_PASSED`). Analytic steps (limits, the Fourier identity in Section 7, the classical series used in the Remark after Theorem 4) are proved or cited in the text and are not machine-checked.

**Revision 2 (2026-12-28), after review by @Schuture.** (1) Theorem 6(2) of Revision 1 is withdrawn as stated: its hypothesis (M1) omitted a short-time term. With the spectrum of $M$ from Theorem 2, the diagonal approximation carries a short-time mass $D(V) \to 1/16$ at $n$ of order $V$, coming from the eigenvalue $1 - 4/v$ and not from single-bond bounces (new Theorem 4(4)). Hypothesis (M1) is replaced by (M1'), which accounts for this term and has a consistent short-time condition, and Theorem 6(2) is restated with (M1'). (2) The statement that single-bond bounces quantitatively explain the finite-size number-variance excess is withdrawn; the Remark after Theorem 4 now gives the correct prefactor $2/\pi^2$ and compares the single-bond contribution with the problem statement's table. (3) Credit: the eigenvalues and multiplicities of $M$, the gap scaling, and the fact that $K_V$ lies outside the conditions of Gnutzmann–Altland and Pluhař–Weidenmüller are already stated in the problem statement (#6891, "Best known result"); Theorem 2 supplies proofs and adds the low-$V$ cases and the two-sided rational gap bounds. See `REVISIONS.md`.

**Revision 3 (2026-12-28), after the second review by @Schuture.** The rate in Theorem 4(3) is corrected. $K_V^{\mathrm{diag}}(\lfloor 2B\tau \rfloor) - 2\tau$ is not $O(V^2 \tau e^{-2V\tau})$: it contains the rounding term $\lfloor 2B\tau \rfloor/B - 2\tau \in (-1/B, 0]$, which is not exponentially small (it equals $-2/(3B)$ at $\tau = 1/3$ for every $V \equiv 2 \pmod 3$, about $-1.34 \times 10^{-3}$ at $V = 32$). Theorem 4(3) now gives the total error as $\frac{1}{B} + O(V^2 \tau e^{-2V\tau})$ and claims the exponential rate only for $K_V^{\mathrm{diag}}(n) - n/B$ with $n = \lfloor 2B\tau \rfloor$. New check `P20`, new negative control `N16`, and `P13` is re-described as a bound on the exponential part only. See `REVISIONS.md`.

---

## 1. Exact Model and Notation

Fix an integer $V \ge 4$, set $v := V - 1 \ge 3$, and let $K_V = (\mathcal{V}, \mathcal{E})$ be the complete graph on vertices $\mathcal{V} = \{1, \dots, V\}$ with $B := |\mathcal{E}| = V(V-1)/2 = Vv/2$ undirected edges. Let
$$\mathcal{B} := \{(i, j) \in \mathcal{V} \times \mathcal{V} : i \ne j\}$$
be the set of $2B = V(V-1)$ directed bonds. For each directed bond $b = (i, j) \in \mathcal{B}$, define:
- its origin $o(b) := i$ and terminus $t(b) := j$,
- its time-reversed bond $\hat{b} := (j, i)$,
- its underlying undirected edge $e(b) := \{i, j\} \in \mathcal{E}$.

A length vector $\ell = (\ell_e)_{e \in \mathcal{E}} \in [1, 2]^B$ is *admissible* if $\{\ell_e : e \in \mathcal{E}\}$ is linearly independent over $\mathbb{Q}$. Set $\mathcal{L} := \sum_{e \in \mathcal{E}} \ell_e \in [B, 2B]$. Identifying each edge $e = \{i, j\}$ with $[0, \ell_e]$, the Kirchhoff (Neumann) Laplacian $H_{V,\ell}$ acts as $-d^2/dx^2$ on $\bigoplus_{e \in \mathcal{E}} H^2(0, \ell_e)$ subject to:
1. **Continuity** at every vertex $j \in \mathcal{V}$: $\psi_e(j) = c_j$ for all edges $e$ incident to $j$;
2. **Kirchhoff current conservation** at every vertex $j \in \mathcal{V}$: $\sum_{e \ni j} \partial_{\mathrm{out}} \psi_e(j) = 0$.

Then $H_{V,\ell}$ is self-adjoint, non-negative, and has purely discrete spectrum $0 = k_0^2 < k_1^2 \le k_2^2 \le \cdots \to \infty$ (with $k_0 = 0$ simple, spanned by the constant function). Let $0 < k_1 \le k_2 \le \cdots$ be the positive square-root eigenvalues repeated by multiplicity, and for $\kappa > 0$ define the unfolded levels
$$x_n(\kappa) := \frac{\mathcal{L}}{\pi}(k_n - \kappa), \qquad n \ge 1.$$
For any continuous compactly supported $f : \mathbb{R} \to [0, \infty)$, the energy-averaged Laplace functional is
$$\Phi_{V,\ell}(f) := \lim_{K \to \infty} \frac{1}{K} \int_0^K \exp\Bigl(-\sum_{n \ge 1} f\bigl(x_n(\kappa)\bigr)\Bigr)\, d\kappa.$$

Define the incidence matrices $E_{\mathrm{out}}, E_{\mathrm{in}} \in \{0, 1\}^{2B \times V}$ and the bond-reversal permutation $J \in \{0, 1\}^{2B \times 2B}$ by
$$(E_{\mathrm{out}} x)_{(i,j)} := x_i, \qquad (E_{\mathrm{in}} x)_{(i,j)} := x_j, \qquad (J \psi)_{(i,j)} := \psi_{(j,i)}.$$
For any $z = (z_e)_{e \in \mathcal{E}} \in \mathbb{C}^B$, define $D(z) := \operatorname{diag}(z_{e(b)})_{b \in \mathcal{B}}$. When $z_e = e^{i\theta_e}$ we write $D(\theta)$, and when $\theta_e = k\ell_e$ we write $D(k)$.

---

## 2. Theorem 1 (Exact Bond-Scattering Operator, $\mathcal{T}^2 = +I$ Time-Reversal Symmetry, and Rational Vertex-Form Determinant Factorization)

**Theorem 1 (Unconditional).** *For every $V \ge 4$ ($v = V - 1$, $B = Vv/2$), define the $2B \times 2B$ Kirchhoff bond-scattering matrix*
$$S := \frac{2}{v} E_{\mathrm{out}} E_{\mathrm{in}}^T - J,$$
*so that $S_{(j,n),(m,j')} = \delta_{j,j'}\bigl(\frac{2}{v} - \delta_{n,m}\bigr)$. Then:*
1. *(Orthogonality and unitarity)* $S^T S = S S^T = I_{2B}$. Consequently, $U(\theta) := D(\theta) S$ is unitary for every $\theta \in \mathbb{R}^B$.
2. *(Exact $\beta = 1$ time-reversal symmetry)* $J^T = J$, $J^2 = I_{2B}$, $(J S)^T = J S$, and $J S J = S^T$. For the unitarily equivalent operator $W(\theta) := D(\theta)^{1/2} S D(\theta)^{1/2}$ and the anti-unitary involution $\mathcal{T} := J \mathcal{K}$ (where $\mathcal{K}$ is complex conjugation), we have $\mathcal{T}^2 = +I_{2B}$ and
   $$\mathcal{T} W(\theta) \mathcal{T}^{-1} = W(\theta)^{-1} \qquad \forall \theta \in \mathbb{R}^B.$$
3. *(Exact bond-form quantization)* For every $k > 0$, $\dim \ker(H_{V,\ell} - k^2) = \dim \ker(I_{2B} - S D(k)) = \dim \ker(I_{2B} - D(k) S)$.
4. *(Exact rational determinant factorization over $\mathbb{Q}(z_1,\dots,z_B)$)* For every $z \in (\mathbb{C} \setminus \{\pm 1\})^B$, define the $V \times V$ symmetric matrix $\tilde{\Lambda}(z)$ by
   $$\tilde{\Lambda}(z)_{ii} := \sum_{j \ne i} \frac{1 + z_{ij}^2}{1 - z_{ij}^2}, \qquad \tilde{\Lambda}(z)_{ij} := \frac{-2 z_{ij}}{1 - z_{ij}^2} \quad (i \ne j).$$
   Then
   $$\det\bigl(I_{2B} - D(z) S\bigr) = \frac{1}{v^V} \left(\prod_{e \in \mathcal{E}} (1 - z_e^2)\right) \det \tilde{\Lambda}(z).$$
   In particular, setting $z_e = e^{i\theta_e}$ with $\theta_e \notin \pi\mathbb{Z}$ for all $e \in \mathcal{E}$ gives $\tilde{\Lambda}(e^{i\theta}) = i \Lambda(\theta)$, where $\Lambda(\theta)_{ii} = \sum_{j \ne i} \cot\theta_{ij}$ and $\Lambda(\theta)_{ij} = -\csc\theta_{ij}$ ($i \ne j$), and
   $$\det\bigl(I_{2B} - D(\theta) S\bigr) = \left(\frac{i}{v}\right)^V \left(\prod_{e \in \mathcal{E}} (1 - e^{2i\theta_e})\right) \det \Lambda(\theta).$$

### Proof of Theorem 1

**Part 1.** Direct entrywise evaluation gives
$$(E_{\mathrm{out}} E_{\mathrm{in}}^T)_{(j,n),(m,j')} = \sum_{u=1}^V (E_{\mathrm{out}})_{(j,n),u} (E_{\mathrm{in}})_{(m,j'),u} = \delta_{j,j'},$$
while $J_{(j,n),(m,j')} = \delta_{j,j'} \delta_{n,m}$. Thus $S_{(j,n),(m,j')} = \delta_{j,j'}(\frac{2}{v} - \delta_{n,m})$. Observe the elementary incidence identities:
$$E_{\mathrm{out}}^T E_{\mathrm{out}} = E_{\mathrm{in}}^T E_{\mathrm{in}} = v I_V, \qquad J E_{\mathrm{out}} = E_{\mathrm{in}}, \qquad J E_{\mathrm{in}} = E_{\mathrm{out}}.$$
Using $S^T = \frac{2}{v} E_{\mathrm{in}} E_{\mathrm{out}}^T - J$, we compute
$$S^T S = \left(\frac{2}{v} E_{\mathrm{in}} E_{\mathrm{out}}^T - J\right)\left(\frac{2}{v} E_{\mathrm{out}} E_{\mathrm{in}}^T - J\right) = \frac{4}{v^2} E_{\mathrm{in}} (v I_V) E_{\mathrm{in}}^T - \frac{2}{v} E_{\mathrm{in}} E_{\mathrm{out}}^T J - \frac{2}{v} J E_{\mathrm{out}} E_{\mathrm{in}}^T + J^2.$$
Since $E_{\mathrm{out}}^T J = (J E_{\mathrm{out}})^T = E_{\mathrm{in}}^T$ and $J E_{\mathrm{out}} = E_{\mathrm{in}}$, the three rank-$V$ terms sum to $(\frac{4}{v} - \frac{2}{v} - \frac{2}{v}) E_{\mathrm{in}} E_{\mathrm{in}}^T = 0$, leaving $S^T S = J^2 = I_{2B}$. Since $S$ is finite-dimensional, $S S^T = I_{2B}$ follows immediately. Unitarity of $U(\theta) = D(\theta) S$ follows from $D(\theta)^* D(\theta) = I_{2B}$.

**Part 2.** Clearly $J^T = J$ and $J^2 = I_{2B}$. Multiplying $S$ on the left by $J$ yields
$$J S = \frac{2}{v} (J E_{\mathrm{out}}) E_{\mathrm{in}}^T - J^2 = \frac{2}{v} E_{\mathrm{in}} E_{\mathrm{in}}^T - I_{2B},$$
which is manifestly real symmetric: $(J S)^T = J S$. Right-multiplying by $J$ gives $J S J = (J S)^T J = S^T J^2 = S^T$. Since $D(\theta)$ is diagonal and symmetric under bond reversal ($\theta_{ij} = \theta_{ji}$), we have $J D(\theta)^{1/2} J = D(\theta)^{1/2}$, whence
$$J W(\theta)^T J = J D(\theta)^{1/2} S^T D(\theta)^{1/2} J = D(\theta)^{1/2} (J S^T J) D(\theta)^{1/2} = D(\theta)^{1/2} S D(\theta)^{1/2} = W(\theta).$$
Since $W(\theta)$ is unitary ($W(\theta)^* = W(\theta)^{-1}$), the anti-unitary operator $\mathcal{T} = J\mathcal{K}$ satisfies $\mathcal{T}^2 = J \overline{J} = J^2 = +I_{2B}$ and
$$\mathcal{T} W(\theta) \mathcal{T}^{-1} = J \overline{W(\theta)} J = J (W(\theta)^*)^T J = (J W(\theta)^T J)^* = W(\theta)^* = W(\theta)^{-1}.$$

**Part 3.** For $k > 0$, the general solution of $-\psi'' = k^2 \psi$ on edge $e = \{j, m\}$ parametrized by distance $x \in [0, \ell_{jm}]$ from $j$ to $m$ is
$$\psi_{jm}(x) = a_{(j,m)} e^{ikx} + a_{(m,j)} e^{ik(\ell_{jm} - x)},$$
which automatically satisfies $\psi_{jm}(\ell_{jm} - x) = \psi_{mj}(x)$ and establishes a linear bijection between $\bigoplus_e \ker(-d^2/dx^2 - k^2)$ and $\mathbb{C}^{2B}$. Continuity at vertex $j$ reads $a_{(j,m)} + e^{ik\ell_{jm}} a_{(m,j)} = c_j$ for all $m \ne j$, and Kirchhoff current conservation at $j$ (divided by $ik \ne 0$) reads $\sum_{m \ne j} (a_{(j,m)} - e^{ik\ell_{jm}} a_{(m,j)}) = 0$. Substituting $a_{(j,m)} = c_j - e^{ik\ell_{jm}} a_{(m,j)}$ into current conservation gives $v c_j = 2 \sum_{m \ne j} e^{ik\ell_{jm}} a_{(m,j)}$, and hence
$$a_{(j,n)} = \sum_{m \ne j} \left(\frac{2}{v} - \delta_{n,m}\right) e^{ik\ell_{jm}} a_{(m,j)} = (S D(k) a)_{(j,n)}.$$
Conversely, any $a \in \ker(I_{2B} - S D(k))$ satisfies both continuity (with $c_j := \frac{2}{v} \sum_{m \ne j} e^{ik\ell_{jm}} a_{(m,j)}$) and current conservation. Finally, $D(k)$ is invertible and $D(k)(I_{2B} - S D(k)) D(k)^{-1} = I_{2B} - D(k) S$, giving $\dim \ker(I_{2B} - S D(k)) = \dim \ker(I_{2B} - D(k) S)$.

**Part 4.** Write
$$I_{2B} - D(z) S = \bigl(I_{2B} + D(z) J\bigr) - \frac{2}{v} D(z) E_{\mathrm{out}} E_{\mathrm{in}}^T =: A(z) - \frac{2}{v} D(z) E_{\mathrm{out}} E_{\mathrm{in}}^T.$$
In the basis grouped into the $B$ unordered edge pairs $\{(i,j), (j,i)\}$, the matrix $A(z) = I_{2B} + D(z) J$ is block-diagonal with $2 \times 2$ blocks
$$A_e(z) = \begin{pmatrix} 1 & z_e \\ z_e & 1 \end{pmatrix}, \qquad \det A_e(z) = 1 - z_e^2, \qquad A_e(z)^{-1} = \frac{1}{1 - z_e^2}\begin{pmatrix} 1 & -z_e \\ -z_e & 1 \end{pmatrix}.$$
Since $z_e \ne \pm 1$, $A(z)$ is invertible with $\det A(z) = \prod_{e \in \mathcal{E}} (1 - z_e^2)$. By the Matrix Determinant Lemma (Weinstein–Aronszajn identity),
$$\det\bigl(I_{2B} - D(z) S\bigr) = \det A(z) \cdot \det\Bigl(I_V - \frac{2}{v} E_{\mathrm{in}}^T A(z)^{-1} D(z) E_{\mathrm{out}}\Bigr).$$
Set $Q(z) := E_{\mathrm{in}}^T A(z)^{-1} D(z) E_{\mathrm{out}} \in \mathbb{C}^{V \times V}$. On each edge block $e = \{i, j\}$,
$$A_e(z)^{-1} D_e(z) = \frac{z_e}{1 - z_e^2} \begin{pmatrix} 1 & -z_e \\ -z_e & 1 \end{pmatrix}.$$
Because $(E_{\mathrm{in}}^T)_{j, b} = \mathbf{1}_{t(b)=j}$ and $(E_{\mathrm{out}})_{b', m} = \mathbf{1}_{o(b')=m}$:
- For $m = j$ (diagonal entry $Q(z)_{jj}$), the paired bonds on edge $e = \{i,j\}$ are $b = (i,j)$ (ending at $j$) and $b' = (j,i)$ (starting at $j$), picking the off-diagonal entry $-z_{ij}^2/(1 - z_{ij}^2)$ of $A_e(z)^{-1} D_e(z)$. Summing over $i \ne j$ gives $Q(z)_{jj} = \sum_{i \ne j} \frac{-z_{ij}^2}{1 - z_{ij}^2}$.
- For $m = i \ne j$ (off-diagonal entry $Q(z)_{ji}$), the unique contributing bond is $b = b' = (i,j)$ (starting at $i$ and ending at $j$), picking the diagonal entry $z_{ij}/(1 - z_{ij}^2)$. Thus $Q(z)_{ji} = \frac{z_{ij}}{1 - z_{ij}^2}$.

Consequently,
$$\Bigl(I_V - \frac{2}{v} Q(z)\Bigr)_{jj} = 1 + \frac{2}{v} \sum_{i \ne j} \frac{z_{ij}^2}{1 - z_{ij}^2} = \frac{1}{v} \sum_{i \ne j} \left(1 + \frac{2 z_{ij}^2}{1 - z_{ij}^2}\right) = \frac{1}{v} \sum_{i \ne j} \frac{1 + z_{ij}^2}{1 - z_{ij}^2} = \frac{1}{v} \tilde{\Lambda}(z)_{jj},$$
and for $i \ne j$,
$$\Bigl(I_V - \frac{2}{v} Q(z)\Bigr)_{ji} = -\frac{2}{v} \frac{z_{ij}}{1 - z_{ij}^2} = \frac{1}{v} \tilde{\Lambda}(z)_{ji}.$$
Thus $I_V - \frac{2}{v} Q(z) = \frac{1}{v} \tilde{\Lambda}(z)$, proving $\det(I_{2B} - D(z) S) = v^{-V} \bigl(\prod_e (1 - z_e^2)\bigr) \det \tilde{\Lambda}(z)$. When $z_e = e^{i\theta_e}$ ($\theta_e \notin \pi\mathbb{Z}$),
$$\frac{1 + e^{2i\theta_e}}{1 - e^{2i\theta_e}} = \frac{e^{-i\theta_e} + e^{i\theta_e}}{e^{-i\theta_e} - e^{i\theta_e}} = \frac{2\cos\theta_e}{-2i\sin\theta_e} = i\cot\theta_e, \qquad \frac{-2 e^{i\theta_e}}{1 - e^{2i\theta_e}} = \frac{-2}{-2i\sin\theta_e} = -i\csc\theta_e,$$
so $\tilde{\Lambda}(e^{i\theta}) = i \Lambda(\theta)$ and $\det \tilde{\Lambda}(e^{i\theta}) = i^V \det \Lambda(\theta)$. $\square$

*(Certified over $\mathbb{Q}$ in `verify_certificate.py`: `P01`, `P02`, `P03`; negative controls `N01`–`N04`.)*

---

## 3. Theorem 2 (Complete Spectral Decomposition of the Classical Markov Operator $M$, Sharp Gap Bounds, and Critical Slow-Mode Scaling)

Define the $2B \times 2B$ classical Markov transition operator $M$ on directed bonds by $M_{b,b'} := |S_{b,b'}|^2$.

**Theorem 2 (Unconditional).** *For every $V \ge 4$ ($v = V - 1$, $B = Vv/2$):*
1. *(Exact algebraic form)* $M$ is doubly stochastic and satisfies
   $$M = \left(1 - \frac{4}{v}\right) J + \frac{4}{v^2} E_{\mathrm{out}} E_{\mathrm{in}}^T.$$
2. *(Complete spectrum across all $2B$ dimensions)* The characteristic polynomial of $M$ splits as
   $$\det(\lambda I_{2B} - M) = (\lambda - 1) \left(\lambda - \left(1 - \frac{4}{v}\right)\right)^{\!\frac{V(V-3)}{2}} \left(\lambda + \left(1 - \frac{4}{v}\right)\right)^{\!\frac{(V-1)(V-2)}{2}} \left(\lambda^2 + \frac{4}{v^2}\lambda - \left(1 - \frac{4}{v}\right)\right)^{\!V-1}.$$
   In particular, the $2B$ eigenvalues (counted with algebraic multiplicity) are:
   - $\lambda_1 = 1$ (multiplicity $1$, Perron–Frobenius constant eigenvector $\mathbf{1}_{\mathcal{B}}$);
   - $\lambda_+ = 1 - \frac{4}{v}$ (multiplicity $\frac{V(V-3)}{2}$, symmetric zero-row-sum bond functions);
   - $\lambda_- = -\left(1 - \frac{4}{v}\right)$ (multiplicity $\frac{(V-1)(V-2)}{2}$, skew-symmetric zero-row-sum bond functions);
   - $\lambda_{\pm}^{(2)} = -\frac{2}{v^2} \pm \sqrt{D(v)}$ (each of multiplicity $V - 1$), where $D(v) := 1 - \frac{4}{v} + \frac{4}{v^4}$.
3. *(Exact trace formula)* For every integer $n \ge 0$, $\operatorname{Tr}(M^n) \in \mathbb{Q}$ is given by
   $$\operatorname{Tr}(M^n) = 1 + \frac{V(V-3)}{2}\left(1 - \frac{4}{v}\right)^n + \frac{(V-1)(V-2)}{2}\left(-1 + \frac{4}{v}\right)^n + (V - 1) p_n(v),$$
   where $p_0(v) = 2$, $p_1(v) = -\frac{4}{v^2}$, and $p_n(v) = -\frac{4}{v^2} p_{n-1}(v) + \left(1 - \frac{4}{v}\right) p_{n-2}(v)$ for $n \ge 2$.
4. *(Low-$V$ anomalies and sharp two-sided rational gap bounds)* Let $\Delta(V) := 1 - \max_{\lambda \ne 1} |\lambda|$ be the spectral gap of $M$.
   - At $V = 4$ ($v = 3$), $D(3) = -\frac{23}{81} < 0$, so $\lambda_{\pm}^{(2)} = -\frac{2}{9} \pm i\frac{\sqrt{23}}{9}$ are non-real complex conjugates with $|\lambda_{\pm}^{(2)}| = \frac{1}{\sqrt{3}} > \frac{1}{3} = |\lambda_{\pm}|$; hence $\Delta(4) = 1 - \frac{1}{\sqrt{3}} \in (\frac{2}{5}, \frac{3}{7})$.
   - At $V = 5$ ($v = 4$), every nonzero entry of $M$ equals $\frac{1}{4}$ (uniform scattering), $D(4) = \frac{1}{64}$, and $M$ has rank $5$ with eigenvalues $1^{(1)}, (-\frac{1}{4})^{(4)}, 0^{(15)}$, so $\Delta(5) = \frac{3}{4}$.
   - For **every** $V \ge 5$ ($v \ge 4$), $D(v) > 0$, all $2B$ eigenvalues of $M$ are real, the dominant nontrivial eigenvalue is $\lambda_-^{(2)} = -\bigl(\frac{2}{v^2} + \sqrt{D(v)}\bigr)$, and $\Delta(V) = 1 - |\lambda_-^{(2)}|$ satisfies the sharp two-sided rational inequality
     $$\frac{2}{v} + \frac{4}{v^3} < \Delta(V) \le \frac{2}{v} + \frac{16}{v^3},$$
     with equality on the right if and only if $V = 5$.
5. *(Exact critical slow-mode scaling)* Every nontrivial eigenvalue $\lambda \ne 1$ satisfies $1 - |\lambda| \le \frac{4}{v}$ for $V \ge 5$, so the slow-mode count is $r(V) = 2B - 1$. Consequently:
   - The Gnutzmann–Altland slow-mode parameter satisfies
     $$\lim_{V \to \infty} \frac{B^2 \Delta(V)^2}{2B - 1} = 1,$$
     violating both the Gnutzmann–Altland gap conditions ($\Delta \sim B^{-\alpha}$ with $\alpha < 1/2$, or $B^2 \Delta^2 / r \to \infty$).
   - The single-bond bounce probability satisfies $|\sigma_{bb}|^2 = (1 - \frac{2}{v})^2 \to 1$, violating the Pluhař–Weidenmüller uniform bounce bound $< 1$ as well as their finite-gap hypothesis.
   - Tanner's mixing parameter satisfies $B \Delta(V) > V \to \infty$, placing $K_V$ strictly inside Tanner's conjectured universality regime ($B \Delta \to \infty$).

### Proof of Theorem 2

**Part 1.** For $b = (j, n)$ and $b' = (m, j')$, if $j \ne j'$ then $M_{b,b'} = 0$; if $j = j'$ then
$$M_{(j,n),(m,j)} = \left(\frac{2}{v} - \delta_{n,m}\right)^2 = \frac{4}{v^2} + \left(1 - \frac{4}{v}\right) \delta_{n,m} = \left(\frac{4}{v^2} E_{\mathrm{out}} E_{\mathrm{in}}^T + \left(1 - \frac{4}{v}\right) J\right)_{(j,n),(m,j)}.$$
Since each row and each column of $S$ has $\ell^2$-norm $1$ (Theorem 1), $M_{b,b'} = |S_{b,b'}|^2 \ge 0$ has all row and column sums equal to $1$.

**Part 2.** Decompose $\mathbb{C}^{2B}$ into $M$-invariant subspaces. First let $\mathcal{W} := \operatorname{span}(\operatorname{im} E_{\mathrm{out}}, \operatorname{im} E_{\mathrm{in}})$. Since $E_{\mathrm{out}} \mathbf{1}_V = E_{\mathrm{in}} \mathbf{1}_V = \mathbf{1}_{\mathcal{B}}$ and the vectors $\{E_{\mathrm{out}} u, E_{\mathrm{in}} u : u \in \mathbf{1}_V^\perp\}$ are linearly independent (as $E_{\mathrm{out}} x + E_{\mathrm{in}} y = 0 \implies x_i + y_j = 0$ for all $i \ne j$, forcing $x = c \mathbf{1}_V, y = -c \mathbf{1}_V$ for $V \ge 3$), we have $\dim \mathcal{W} = 2V - 1$.

Its orthogonal complement is $\mathcal{V}_0 := \mathcal{W}^\perp = \ker(E_{\mathrm{out}}^T) \cap \ker(E_{\mathrm{in}}^T)$, of dimension $2B - (2V - 1) = V^2 - 3V + 1$. For every $f \in \mathcal{V}_0$, we have $E_{\mathrm{in}}^T f = 0$, hence $M f = (1 - \frac{4}{v}) J f$. Moreover, $J$ preserves $\mathcal{V}_0$ because $E_{\mathrm{out}}^T J = E_{\mathrm{in}}^T$ and $E_{\mathrm{in}}^T J = E_{\mathrm{out}}^T$. Decomposing $\mathcal{V}_0 = \mathcal{V}_0^+ \oplus \mathcal{V}_0^-$ into the $+1$ and $-1$ eigenspaces of $J$:
- $\mathcal{V}_0^+$ consists of real/complex symmetric $V \times V$ matrices with zero diagonal and zero row sums. The map taking a symmetric zero-diagonal matrix to its row-sum vector in $\mathbb{C}^V$ is surjective for $V \ge 3$ (the adjacency matrix of $K_V$ has eigenvalues $V-1$ and $-1$, all nonzero, so its image is all of $\mathbb{C}^V$; explicitly, for any $r \in \mathbb{C}^V$, $A_{ij} = \frac{r_i + r_j}{V-2} - \frac{\sum_m r_m}{(V-1)(V-2)}$ for $i \ne j$ has row sum $r_i$). Hence $\dim \mathcal{V}_0^+ = B - V = \frac{V(V-3)}{2}$, and $M|_{\mathcal{V}_0^+} = (1 - \frac{4}{v}) I$.
- $\mathcal{V}_0^-$ consists of skew-symmetric $V \times V$ matrices with zero row sums. The row-sum map into $\mathbf{1}_V^\perp$ is surjective (for $r \in \mathbf{1}_V^\perp$, $A_{ij} = \frac{r_i - r_j}{V}$ is skew-symmetric with row sum $r_i$). Hence $\dim \mathcal{V}_0^- = B - (V - 1) = \frac{(V-1)(V-2)}{2}$, and $M|_{\mathcal{V}_0^-} = -(1 - \frac{4}{v}) I$.

On $\mathcal{W}$, decompose $\mathcal{W} = \operatorname{span}(\mathbf{1}_{\mathcal{B}}) \oplus \mathcal{W}_\perp$ where $\mathcal{W}_\perp = \{E_{\mathrm{out}} x + E_{\mathrm{in}} y : x, y \in \mathbf{1}_V^\perp\}$. On $\mathbf{1}_{\mathcal{B}}$, $M \mathbf{1}_{\mathcal{B}} = \mathbf{1}_{\mathcal{B}}$ (eigenvalue $\lambda_1 = 1$, multiplicity $1$). For any $u \in \mathbf{1}_V^\perp$, note that $(E_{\mathrm{in}}^T E_{\mathrm{out}} u)_j = \sum_{i \ne j} u_i = -u_j$ and $(E_{\mathrm{in}}^T E_{\mathrm{in}} u)_j = v u_j$, while $J E_{\mathrm{out}} u = E_{\mathrm{in}} u$ and $J E_{\mathrm{in}} u = E_{\mathrm{out}} u$. Therefore:
$$M(E_{\mathrm{out}} u) = \left(1 - \frac{4}{v}\right) E_{\mathrm{in}} u - \frac{4}{v^2} E_{\mathrm{out}} u, \qquad M(E_{\mathrm{in}} u) = \left(1 - \frac{4}{v}\right) E_{\mathrm{out}} u + \frac{4}{v} E_{\mathrm{out}} u = E_{\mathrm{out}} u.$$
Thus the $2$-dimensional plane $\operatorname{span}(E_{\mathrm{out}} u, E_{\mathrm{in}} u)$ is $M$-invariant, and in the basis $(E_{\mathrm{out}} u, E_{\mathrm{in}} u)$ the restriction of $M$ has matrix
$$M_2(v) = \begin{pmatrix} -\frac{4}{v^2} & 1 \\ 1 - \frac{4}{v} & 0 \end{pmatrix},$$
whose characteristic polynomial is $\lambda^2 + \frac{4}{v^2} \lambda - (1 - \frac{4}{v}) = 0$. Choosing a basis of $V - 1$ vectors $u \in \mathbf{1}_V^\perp$ gives $V - 1$ identical $2 \times 2$ blocks, completing the factorization of $\det(\lambda I_{2B} - M)$ across all $1 + \frac{V(V-3)}{2} + \frac{(V-1)(V-2)}{2} + 2(V-1) = 2B$ dimensions.

**Part 3.** Immediate from Part 2 and Newton's identities for the power sums $p_n(v) = (\lambda_+^{(2)})^n + (\lambda_-^{(2)})^n$ of the roots of $\lambda^2 + \frac{4}{v^2} \lambda - (1 - \frac{4}{v}) = 0$.

**Part 4.**
- For $V = 4$ ($v = 3$): $D(3) = 1 - \frac{4}{3} + \frac{4}{81} = -\frac{23}{81} < 0$, so $|\lambda_{\pm}^{(2)}|^2 = \frac{4}{81} + \frac{23}{81} = \frac{1}{3}$, while $|\lambda_{\pm}| = \frac{1}{3} < \frac{1}{\sqrt{3}}$. Since $(1 - \frac{2}{5})^2 = \frac{9}{25} > \frac{1}{3} > \frac{16}{49} = (1 - \frac{3}{7})^2$, we have $\frac{2}{5} < \Delta(4) = 1 - \frac{1}{\sqrt{3}} < \frac{3}{7}$.
- For $V = 5$ ($v = 4$): $1 - \frac{4}{v} = 0$ and $\frac{4}{v^2} = \frac{1}{4}$, so $\lambda_{\pm} = 0$, $D(4) = \frac{1}{64}$, $\lambda_+^{(2)} = 0$, and $\lambda_-^{(2)} = -\frac{1}{4}$, giving $\Delta(5) = \frac{3}{4}$.
- For all $V \ge 5$ ($v \ge 4$): $D(v) = 1 - \frac{4}{v} + \frac{4}{v^4} > 0$, so $\lambda_{\pm}^{(2)} \in \mathbb{R}$ and $|\lambda_-^{(2)}| = \frac{2}{v^2} + \sqrt{D(v)} > |\lambda_+^{(2)}|$. Furthermore, $D(v) - (1 - \frac{4}{v})^2 = \frac{4}{v}(1 - \frac{4}{v}) + \frac{4}{v^4} > 0$, so $\sqrt{D(v)} > 1 - \frac{4}{v}$ and hence $|\lambda_-^{(2)}| > |\lambda_{\pm}| = 1 - \frac{4}{v}$. Thus $\Delta(V) = 1 - \frac{2}{v^2} - \sqrt{D(v)}$.

Now set $a(v) := 1 - \frac{2}{v} - \frac{2}{v^2}$. For all $v \ge 4$, $a(v) \ge \frac{3}{8} > 0$, and direct expansion gives the exact polynomial identity
$$a(v)^2 - D(v) = \left(1 - \frac{4}{v} + \frac{8}{v^3} + \frac{4}{v^4}\right) - \left(1 - \frac{4}{v} + \frac{4}{v^4}\right) = \frac{8}{v^3}.$$
Dividing by $a(v) + \sqrt{D(v)} > 0$ yields the exact identity
$$\Delta(V) - \frac{2}{v} = a(v) - \sqrt{D(v)} = \frac{8/v^3}{a(v) + \sqrt{D(v)}}.$$
Since $a'(v) = \frac{2}{v^2} + \frac{4}{v^3} > 0$ and $D'(v) = \frac{4}{v^5}(v^3 - 4) > 0$ for all $v \ge 4$, the denominator $a(v) + \sqrt{D(v)}$ is strictly increasing on $[4, \infty)$, with minimum value $a(4) + \sqrt{D(4)} = \frac{3}{8} + \frac{1}{8} = \frac{1}{2}$ at $v = 4$ and supremum $\lim_{v \to \infty} (a(v) + \sqrt{D(v)}) = 2$. Therefore, for all $v \ge 4$,
$$\frac{4}{v^3} = \frac{8/v^3}{2} < \Delta(V) - \frac{2}{v} \le \frac{8/v^3}{1/2} = \frac{16}{v^3},$$
with equality on the right if and only if $v = 4$ ($V = 5$).

**Part 5.** Using $B = Vv/2$, $2B - 1 = Vv - 1$, and $\Delta(V) = \frac{2}{v} + O(v^{-3})$ from Part 4:
$$\frac{B^2 \Delta(V)^2}{2B - 1} = \frac{(V^2 v^2 / 4)(4/v^2 + O(v^{-4}))}{Vv - 1} = \frac{V^2}{V(V-1) - 1} + O(V^{-2}) \xrightarrow{V \to \infty} 1,$$
while $B \Delta(V) > \frac{Vv}{2} \cdot \frac{2}{v} = V \to \infty$ and $|\sigma_{bb}|^2 = (1 - \frac{2}{v})^2 \to 1$. $\square$

*(Certified over $\mathbb{Q}$ in `verify_certificate.py`: `P04`–`P08`; negative controls `N05`–`N08`.)*

*Credit (Revision 2).* The eigenvalues $1 - 4/v$, $-(1 - 4/v)$ with multiplicities $V(V-3)/2$, $(V-1)(V-2)/2$, the quadratic $\lambda^2 + (4/v^2)\lambda - (1 - 4/v) = 0$ with multiplicity $V - 1$, the gap $\Delta \approx 2/V$, the boundedness of $B^2\Delta^2/r$ and the bounce product $(1 - 2/v)^2 \to 1$ are stated in the problem statement (#6891, "Best known result"). What Theorem 2 adds is a proof of the full factorization, the $V = 4$ and $V = 5$ cases, and the two-sided rational bounds of Part 4.

---

## 4. Theorem 3 (Uniform Weyl Counting Law, Eigenphase Speed Bounds, and Barra–Gaspard Torus Equidistribution for $\Phi_{V,\ell}(f)$)

**Theorem 3 (Unconditional).** *Fix $V \ge 4$ and any length vector $\ell \in [1, 2]^B$.*
1. *(Strict eigenphase speeds and uniform Weyl remainder)* Let $e^{i\theta_1(k)}, \dots, e^{i\theta_{2B}(k)}$ be the eigenvalues of the unitary matrix $U(k) = D(k) S$, unwrapped continuously as piecewise real-analytic functions $\theta_j : (0, \infty) \to \mathbb{R}$. Then at every non-collision point $k > 0$,
   $$1 \le \ell_{\min} \le \theta_j'(k) = \langle \psi_j(k), L \psi_j(k) \rangle \le \ell_{\max} \le 2, \qquad \sum_{j=1}^{2B} \theta_j'(k) = \operatorname{Tr}(L) = 2\mathcal{L},$$
   where $L := \operatorname{diag}(\ell_{e(b)})_{b \in \mathcal{B}}$ and $\psi_j(k)$ is a unit eigenvector for $e^{i\theta_j(k)}$. Consequently, for every $0 < k_a < k_b$, the eigenvalue count $N(k_a, k_b] := \#\{n \ge 1 : k_a < k_n \le k_b\}$ satisfies
   $$\left| N(k_a, k_b] - \frac{\mathcal{L}}{\pi}(k_b - k_a) \right| < 2B,$$
   and any interval of width $X > 0$ mean spacings ($k_b - k_a = \frac{\pi X}{\mathcal{L}}$) contains at most $2B\bigl(\lfloor X / \mathcal{L} \rfloor + 1\bigr)$ eigenvalues.
2. *(Barra–Gaspard torus representation and continuity in $\ell$)* For $\phi \in \mathbb{T}^B = (\mathbb{R}/2\pi\mathbb{Z})^B$ and $s \in \mathbb{R}$, set
   $$U_{\ell}(\phi; s) := \operatorname{diag}\!\left(e^{i(\phi_{e(b)} + \frac{\pi \ell_{e(b)}}{\mathcal{L}} s)}\right)_{b \in \mathcal{B}} S.$$
   For any continuous compactly supported $f : \mathbb{R} \to [0, \infty)$, define
   $$F_{V,\ell,f}(\phi) := \exp\Bigl(-\sum_{s \in \mathbb{R} : \det(I_{2B} - U_{\ell}(\phi; s)) = 0} f(s)\Bigr) \in (0, 1],$$
   where zeros $s$ are counted with algebraic multiplicity $\dim \ker(I_{2B} - U_{\ell}(\phi; s))$. Then $(\ell, \phi) \mapsto F_{V,\ell,f}(\phi)$ is continuous on $[1,2]^B \times \mathbb{T}^B$ and depends on $\ell$ only through the normalized speed vector $w = \ell / \mathcal{L}$. For every *admissible* $\ell \in [1,2]^B$, the limit $\Phi_{V,\ell}(f)$ exists and equals the Haar torus integral
   $$\Phi_{V,\ell}(f) = \int_{\mathbb{T}^B} F_{V,\ell,f}(\phi)\, d\mu_{\mathrm{Haar}}(\phi).$$
3. *(Equal-length unitary-ensemble specialization)* Extending $\Phi_{V,\ell}(f)$ continuously to the equal-length point $\ell = \mathbf{1} = (1, \dots, 1)$ gives $U_{\mathbf{1}}(\phi; s) = e^{i \frac{\pi}{B} s} U(\phi)$, where $U(\phi) = D(\phi) S$. Hence
   $$\Phi_{V,\mathbf{1}}(f) = \mathbb{E}_{\phi \sim \mathrm{Unif}(\mathbb{T}^B)} \left[ \exp\Bigl(-\sum_{j=1}^{2B} \sum_{m \in \mathbb{Z}} f\!\left(\frac{B}{\pi}(\theta_j(\phi) + 2\pi m)\right)\Bigr) \right],$$
   where $e^{-i\theta_j(\phi)}$ ($\theta_j(\phi) \in (-\pi, \pi]$) are the $2B$ eigenvalues of $U(\phi)$.

### Proof of Theorem 3

**Part 1.** Differentiating $U(k) = D(k) S$ gives $U'(k) = i L D(k) S = i L U(k)$, so $-i U(k)^* U'(k) = U(k)^* L U(k)$ is positive definite with eigenvalues equal to those of $L$ (namely each $\ell_e$ with multiplicity $2$). By analytic perturbation theory for unitary one-parameter families $k \mapsto U(k)$ (Kato–Rellich), the eigenvalues $e^{i\theta_j(k)}$ and orthonormal eigenvectors $\psi_j(k)$ admit piecewise real-analytic branches with Hellmann–Feynman derivative
$$\theta_j'(k) = \langle \psi_j(k), (-i U(k)^* U'(k)) \psi_j(k) \rangle = \langle U(k)\psi_j(k), L U(k)\psi_j(k) \rangle \in [\ell_{\min}, \ell_{\max}] \subset [1, 2].$$
Summing over the orthonormal basis $\{U(k)\psi_j(k)\}_{j=1}^{2B}$ gives $\sum_{j=1}^{2B} \theta_j'(k) = \operatorname{Tr}(L) = 2\mathcal{L}$.

By Theorem 1(3), $k^2 > 0$ is an eigenvalue of $H_{V,\ell}$ of multiplicity $m$ if and only if $e^{i\theta_j(k)} = 1$ for exactly $m$ indices $j$. Since every $\theta_j(k)$ is strictly increasing, the number of times $\theta_j$ crosses an integer multiple of $2\pi$ on $(k_a, k_b]$ is
$$N_j(k_a, k_b] = \left\lfloor \frac{\theta_j(k_b)}{2\pi} \right\rfloor - \left\lfloor \frac{\theta_j(k_a)}{2\pi} \right\rfloor = \frac{\theta_j(k_b) - \theta_j(k_a)}{2\pi} + r_j, \qquad |r_j| < 1.$$
Summing over $j = 1, \dots, 2B$ and using $\sum_{j=1}^{2B} (\theta_j(k_b) - \theta_j(k_a)) = \int_{k_a}^{k_b} 2\mathcal{L}\, dk = 2\mathcal{L}(k_b - k_a)$ yields
$$\left| N(k_a, k_b] - \frac{\mathcal{L}}{\pi}(k_b - k_a) \right| = \left| \sum_{j=1}^{2B} r_j \right| < 2B.$$
For $k_b - k_a = \frac{\pi X}{\mathcal{L}}$, each branch advances by $\theta_j(k_b) - \theta_j(k_a) \le \frac{2\pi X}{\mathcal{L}}$ (since $\theta_j' \le 2$), so $N_j(k_a, k_b] \le \lfloor X / \mathcal{L} \rfloor + 1$; summing over $j = 1, \dots, 2B$ gives the deterministic window bound.

**Part 2.** Fix $f \in C_c(\mathbb{R}; [0, \infty))$ with $\operatorname{supp}(f) \subset [-R, R]$. For every $\kappa > \frac{\pi R}{\mathcal{L}}$, writing $k = \kappa + \frac{\pi}{\mathcal{L}} s$ gives $k > 0$ for all $s \in [-R, R]$ and $D(k) S = U_{\ell}(\kappa \ell \bmod 2\pi; s)$. Thus the integrand of $\Phi_{V,\ell}(f)$ at $\kappa > \frac{\pi R}{\mathcal{L}}$ equals $F_{V,\ell,f}(\kappa \ell \bmod 2\pi)$.

To see continuity of $(\ell, \phi) \mapsto F_{V,\ell,f}(\phi)$ on $[1,2]^B \times \mathbb{T}^B$, consider the unwrapped eigenphases $\vartheta_j(\ell, \phi; s)$ of $U_{\ell}(\phi; s)$. By Part 1, $\partial_s \vartheta_j(\ell, \phi; s) \ge \frac{\pi \ell_{\min}}{\mathcal{L}} \ge \frac{\pi}{2B} > 0$ uniformly on $[1,2]^B \times \mathbb{T}^B \times [-R, R]$. By Rouché's theorem (or uniform continuity of the eigenvalues of $U_{\ell}(\phi; s)$ on compact sets combined with the uniform positive lower bound on $\partial_s \vartheta_j$), the finite multiset of real zeros of $\det(I_{2B} - U_{\ell}(\phi; s))$ in $[-R-1, R+1]$ varies continuously in the vague topology of Radon point measures as $(\ell, \phi)$ varies in $[1,2]^B \times \mathbb{T}^B$. Because $f$ is continuous and supported in $[-R, R]$, $\sum_s f(s)$ and hence $F_{V,\ell,f}(\phi) = \exp(-\sum_s f(s))$ is continuous on $[1,2]^B \times \mathbb{T}^B$.

Since $\ell$ is admissible ($\ell_1, \dots, \ell_B$ are $\mathbb{Q}$-linearly independent), the linear flow $\kappa \mapsto \kappa \ell \bmod 2\pi$ on $\mathbb{T}^B$ is uniquely ergodic with respect to $\mu_{\mathrm{Haar}}$ (Kronecker–Weyl). Because $F_{V,\ell,f} \in C(\mathbb{T}^B)$ and the finite segment $\kappa \in [0, \frac{\pi R}{\mathcal{L}}]$ contributes $O(1/K) \to 0$,
$$\Phi_{V,\ell}(f) = \lim_{K \to \infty} \frac{1}{K} \int_0^K F_{V,\ell,f}(\kappa \ell \bmod 2\pi)\, d\kappa = \int_{\mathbb{T}^B} F_{V,\ell,f}(\phi)\, d\mu_{\mathrm{Haar}}(\phi).$$
Dependence solely on $w = \ell / \mathcal{L}$ is manifest in the definition of $U_{\ell}(\phi; s)$, and continuity in $\ell \in [1,2]^B$ follows from dominated convergence on the compact torus $\mathbb{T}^B$.

**Part 3.** At $\ell = \mathbf{1}$, $\mathcal{L} = B$, so $U_{\mathbf{1}}(\phi; s) = e^{i \frac{\pi}{B} s} U(\phi)$. Thus $\det(I_{2B} - U_{\mathbf{1}}(\phi; s)) = 0$ if and only if $e^{i \frac{\pi}{B} s} e^{-i\theta_j(\phi)} = 1$ for some $j \in \{1, \dots, 2B\}$, i.e., $s = \frac{B}{\pi}(\theta_j(\phi) + 2\pi m)$ for $m \in \mathbb{Z}$. $\square$

*(Certified over $\mathbb{Q}$ in `verify_certificate.py`: `P09`, `P16`.)*

---

## 5. Theorem 4 (Exact Rational Form Factor $K_V(1..4)$, Single-Bond Bounce Anomaly, and Convergence Rate of the Diagonal Approximation)

For the equal-length unitary ensemble $U(\phi) = D(\phi) S$ with $\phi \sim \mathrm{Unif}(\mathbb{T}^B)$, define the discrete spectral form factor at integer step $n \ge 1$ (scaled time $\tau = n/(2B)$) by
$$K_V(n) := \frac{1}{2B} \mathbb{E}_{\phi \sim \mathrm{Unif}(\mathbb{T}^B)} \left[ \left| \operatorname{Tr}\bigl(U(\phi)^n\bigr) \right|^2 \right],$$
and define the classical time-reversal-invariant diagonal approximation by
$$K_V^{\mathrm{diag}}(n) := \frac{n}{B} \operatorname{Tr}(M^n).$$

**Theorem 4 (Unconditional).** *For every $V \ge 4$ ($v = V - 1$, $B = Vv/2$):*
1. *(Exact rational form factor for $n = 1, 2, 3, 4$)*
   $$K_V(1) = 0, \qquad K_V(2) = 2\left(1 - \frac{2}{v}\right)^4, \qquad K_V(3) = \frac{384(V - 2)}{v^6},$$
   $$K_V(4) = 2\left(1 - \frac{2}{v}\right)^8 + 8(V - 2)\left(1 - \frac{2}{v}\right)^4 \left(\frac{2}{v}\right)^4 + 8(V - 2)(V - 3)\left(\frac{2}{v}\right)^8.$$
   In particular, as $V \to \infty$, $K_V(2) \to 2$ and $K_V(4) \to 2$ (rather than $0$), whereas $K_V(3) = O(V^{-5}) \to 0$.
2. *(Exact single-bond bounce spike and $O(1/V)$ total unfolded spectral weight)* For every integer $m \ge 1$, the unique closed walks of length $2m$ supported on a single undirected edge $e \in \mathcal{E}$ contribute the exact term
   $$K_V^{\mathrm{1\text{-}bond}}(2m) = 2\left(1 - \frac{2}{v}\right)^{4m} \xrightarrow{V \to \infty} 2$$
   to $K_V(2m)$. Summing over all $m \ge 1$ with the unfolded spectral measure $\frac{1}{2B}$ yields the exact rational total weight
   $$W_{\mathrm{1\text{-}bond}}(V) := \frac{1}{2B} \sum_{m=1}^{\infty} K_V^{\mathrm{1\text{-}bond}}(2m) = \frac{(v - 2)^4}{4 V v (v - 1)(v^2 - 2v + 2)} = \frac{1}{4V} + O(V^{-2}) \xrightarrow{V \to \infty} 0.$$
3. *(Convergence of the diagonal approximation to the GOE linear ramp; rate corrected in Revision 3)* For every $V \ge 5$ and every fixed macroscopic scaled time $\tau > 0$, with $n = \lfloor 2B\tau \rfloor$,
   $$K_V^{\mathrm{diag}}(n) - 2\tau = \Bigl(\frac{n}{B} - 2\tau\Bigr) + \Bigl(K_V^{\mathrm{diag}}(n) - \frac{n}{B}\Bigr), \qquad -\frac{1}{B} < \frac{n}{B} - 2\tau \le 0,$$
   $$\left| K_V^{\mathrm{diag}}(n) - \frac{n}{B} \right| = \frac{n}{B}\left|\operatorname{Tr}(M^n) - 1\right| \le \frac{2n}{B}(2B - 1)\left(1 - \frac{2}{v}\right)^{n} \le 4e^{1/2}\,\tau V^2 e^{-2V\tau},$$
   so only $K_V^{\mathrm{diag}}(n) - n/B$ decays exponentially, as $O(V^2 \tau e^{-2V\tau})$, and
   $$\left| K_V^{\mathrm{diag}}(\lfloor 2B\tau \rfloor) - 2\tau \right| \le \frac{1}{B} + \frac{2n}{B}(2B - 1)\left(1 - \frac{2}{v}\right)^{n} = \frac{1}{B} + O(V^2 \tau e^{-2V\tau}) \xrightarrow{V \to \infty} 0.$$
   The rounding term $\frac{n}{B} - 2\tau$ vanishes exactly when $2B\tau \in \mathbb{Z}$, but it is not exponentially small in general: for $\tau = 1/3$ and every $V \equiv 2 \pmod 3$ it equals $-\frac{2}{3B}$ (about $-1.34 \times 10^{-3}$ at $V = 32$), so along that subsequence $|K_V^{\mathrm{diag}}(n) - 2\tau| = \frac{2}{3B} + O(V^2 e^{-2V/3})$, which is of order $1/B$ and not $O(V^2 \tau e^{-2V\tau})$. This convergence is pointwise in $\tau > 0$ and is not uniform as $\tau \downarrow 0$; see Part 4.
4. *(Short-time mass of the diagonal approximation; added in Revision 2)* For every $V \ge 4$ the series $G(V) := \sum_{n \ge 1} n\bigl(\operatorname{Tr}(M^n) - 1\bigr)$ converges absolutely, and
   $D(V) := \frac{1}{2B}\sum_{n \ge 1}\Bigl(K_V^{\mathrm{diag}}(n) - \frac{n}{B}\Bigr) = \frac{G(V)}{2B^2} = \frac{v^7 + v^6 - 59v^5 + 195v^4 - 178v^3 + 80v^2 - 104v + 32}{16\,v\,(v-2)^2(v+1)^4}.$
   The eigenvalue $\lambda_+ = 1 - \frac{4}{v}$ contributes $\frac{(V-3)(v-4)}{16Vv}$, the eigenvalue $\lambda_- = -(1 - \frac{4}{v})$ contributes $-\frac{(v-1)(v-4)}{4V^2(v-2)^2}$, and the quadratic block contributes $\frac{v^3 - 4v^2 - 4}{2V^4}$. For every $V \ge 6$, $|D(V) - \frac{1}{16}| < \frac{4}{v}$, so $D(V) \to \frac{1}{16}$. Consequently, for every real even $\hat{h} \in C^1_c(\mathbb{R})$ with support in $[-R, R]$ and every $V \ge 5$, writing $f(\tau) := 2\tau\hat{h}(\tau)$,
   $\left|\frac{1}{2B}\sum_{n \ge 1}\hat{h}\Bigl(\frac{n}{2B}\Bigr) K_V^{\mathrm{diag}}(n) - \int_0^\infty 2\tau\hat{h}(\tau)\, d\tau - \hat{h}(0)\, D(V)\right| \le \frac{(R+1)\|f'\|_\infty}{2B} + \frac{\|\hat{h}'\|_\infty}{2V},$
   and therefore
   $\lim_{V \to \infty}\frac{1}{2B}\sum_{n \ge 1}\hat{h}\Bigl(\frac{n}{2B}\Bigr) K_V^{\mathrm{diag}}(n) = \int_0^\infty 2\tau\hat{h}(\tau)\, d\tau + \frac{\hat{h}(0)}{16}.$
   The extra $\hat{h}(0)/16$ comes from $n$ of order $V$ (scaled time $\tau$ of order $1/V$), where the $\frac{V(V-3)}{2}$-fold eigenvalue $1 - \frac{4}{v}$ dominates $\operatorname{Tr}(M^n) - 1$. It is not produced by the single-bond bounces, whose total weight is $W_{\mathrm{1\text{-}bond}}(V) = O(1/V)$ by Part 2.

### Proof of Theorem 4

Expanding $\operatorname{Tr}(U(\phi)^n)$ over closed walks $\gamma = (b_0 \to b_1 \to \cdots \to b_n = b_0)$ of length $n$ on directed bonds $\mathcal{B}$,
$$\operatorname{Tr}\bigl(U(\phi)^n\bigr) = \sum_{\gamma \text{ closed, } |\gamma|=n} A(\gamma) \exp\Bigl(i \sum_{e \in \mathcal{E}} m_e(\gamma) \phi_e\Bigr), \qquad A(\gamma) := \prod_{t=0}^{n-1} S_{b_{t+1}, b_t},$$
where $m_e(\gamma) \in \mathbb{Z}_{\ge 0}$ is the number of times $\gamma$ traverses undirected edge $e$. By orthogonality of characters on $\mathbb{T}^B$, $\mathbb{E}_\phi[e^{i\sum_e (m_e(\gamma) - m_e(\gamma'))\phi_e}] = \mathbf{1}_{m(\gamma) = m(\gamma')}$. Thus
$$K_V(n) = \frac{1}{2B} \sum_{\mathbf{m} \in \mathbb{Z}_{\ge 0}^B} \left( \sum_{\gamma : m(\gamma) = \mathbf{m}} A(\gamma) \right)^{\!2}.$$

**Part 1.**
- *$n = 1$:* Since $K_V$ is simple (no self-loops), $S_{b,b} = 0$ for all $b \in \mathcal{B}$, so $\operatorname{Tr}(U(\phi)) = 0$ and $K_V(1) = 0$.
- *$n = 2$:* A closed walk of length $2$ must bounce on a single edge $e = \{i,j\}$: $(i,j) \to (j,i) \to (i,j)$ or $(j,i) \to (i,j) \to (j,i)$. There are $B$ edge classes, each containing $2$ walks of amplitude $(\frac{2}{v} - 1)^2 = (1 - \frac{2}{v})^2$. Hence $K_V(2) = \frac{1}{2B} \cdot B \cdot [2(1 - \frac{2}{v})^2]^2 = 2(1 - \frac{2}{v})^4$.
- *$n = 3$:* A closed walk of length $3$ on directed bonds cannot backtrack (if step $1$ backtracks along $e$, step $3$ cannot return to the starting bond in one step without a self-loop), so it must traverse a directed triangle $i \to j \to m \to i$ with $i,j,m$ distinct. There are $\binom{V}{3} = \frac{B(V-2)}{3}$ unordered triangles, each supporting $2 \times 3 = 6$ closed walks of amplitude $(\frac{2}{v})^3$. Hence
  $$K_V(3) = \frac{1}{2B} \cdot \frac{B(V-2)}{3} \cdot \left(6 \cdot \frac{8}{v^3}\right)^2 = \frac{384(V-2)}{v^6}.$$
- *$n = 4$:* Any closed walk of length $4$ on directed bonds partitions into exactly three disjoint topological edge-multiset types:
  1. *Type I (single-bond 4-bounce, $\{e^4\}$):* $B$ classes, $2$ walks per class, amplitude $(\frac{2}{v} - 1)^4 = (1 - \frac{2}{v})^4$. Contribution: $\frac{1}{2B} \cdot B \cdot [2(1 - \frac{2}{v})^4]^2 = 2(1 - \frac{2}{v})^8$.
  2. *Type II (2-edge wedge, $\{e_1^2, e_2^2\}$ with $e_1 = \{i,j\}, e_2 = \{j,m\}$):* $V\binom{V-1}{2} = B(V-2)$ classes. Any closed walk of length $4$ using $e_1$ twice and $e_2$ twice must visit $j \to i \to j \to m \to j$ up to cyclic shift, giving $4$ walks per class (each with $2$ backscatters and $2$ forward scatters, amplitude $(\frac{2}{v}-1)^2(\frac{2}{v})^2$). Contribution: $\frac{1}{2B} \cdot B(V-2) \cdot [4(1 - \frac{2}{v})^2(\frac{2}{v})^2]^2 = 8(V-2)(1 - \frac{2}{v})^4(\frac{2}{v})^4$.
  3. *Type III (4-cycle, $\{e_1, e_2, e_3, e_4\}$ forming a $C_4$):* $3\binom{V}{4} = \frac{B(V-2)(V-3)}{4}$ classes, each with $2 \times 4 = 8$ walks of amplitude $(\frac{2}{v})^4$. Contribution: $\frac{1}{2B} \cdot \frac{B(V-2)(V-3)}{4} \cdot [8(\frac{2}{v})^4]^2 = 8(V-2)(V-3)(\frac{2}{v})^8$.
  (Two disjoint edges $\{e_1^2, e_2^2\}$ cannot support a connected walk.) Summing Types I–III gives $K_V(4)$.

**Part 2.** For any $m \ge 1$, the edge-multiset $\{e^{2m}\}$ supported on a single edge $e = \{i,j\}$ contains exclusively the $2$ alternating bounce walks starting at $(i,j)$ or $(j,i)$, each of amplitude $(\frac{2}{v}-1)^{2m} = (1 - \frac{2}{v})^{2m}$. Thus
$$K_V^{\mathrm{1\text{-}bond}}(2m) = \frac{1}{2B} \cdot B \cdot \left(2\left(1 - \frac{2}{v}\right)^{2m}\right)^2 = 2\left(1 - \frac{2}{v}\right)^{4m}.$$
Setting $q := (1 - \frac{2}{v})^4 \in (0, 1)$, the geometric sum is
$$W_{\mathrm{1\text{-}bond}}(V) = \frac{1}{2B} \sum_{m=1}^{\infty} 2 q^m = \frac{1}{B} \cdot \frac{q}{1 - q} = \frac{2}{Vv} \cdot \frac{(v-2)^4}{v^4 - (v-2)^4}.$$
Factoring $v^4 - (v-2)^4 = (v^2 - (v-2)^2)(v^2 + (v-2)^2) = 4(v-1) \cdot 2(v^2 - 2v + 2) = 8(v-1)(v^2 - 2v + 2)$ gives
$$W_{\mathrm{1\text{-}bond}}(V) = \frac{(v-2)^4}{4 V v (v-1)(v^2 - 2v + 2)} = \frac{1}{4V} + O(V^{-2}).$$

**Part 3.** By Theorem 2(2,4), for every $V \ge 5$, $M$ has one eigenvalue $\lambda_1 = 1$ and $2B - 1$ nontrivial real eigenvalues all satisfying $|\lambda| \le |\lambda_-^{(2)}| = 1 - \Delta(V) < 1 - \frac{2}{v}$. Hence for $n = \lfloor 2B\tau \rfloor$,
$$|\operatorname{Tr}(M^n) - 1| \le (2B - 1)\left(1 - \frac{2}{v}\right)^n.$$
Using $|\frac{n}{B} - 2\tau| = \frac{2B\tau - \lfloor 2B\tau \rfloor}{B} < \frac{1}{B}$ and $\frac{n}{B} \le 2\tau$, we obtain
$$\left|K_V^{\mathrm{diag}}(n) - 2\tau\right| \le \left|\frac{n}{B} - 2\tau\right| + \frac{n}{B}|\operatorname{Tr}(M^n) - 1| \le \frac{1}{B} + \frac{2n}{B}(2B - 1)\left(1 - \frac{2}{v}\right)^n.$$
The second term is an upper bound (with a spare factor $2$) for $|K_V^{\mathrm{diag}}(n) - \frac{n}{B}| = \frac{n}{B}|\operatorname{Tr}(M^n) - 1|$. Since $\frac{n}{B} \le 2\tau$, $2B - 1 < V^2$, $1 - x \le e^{-x}$ and $n > 2B\tau - 1 = Vv\tau - 1$, it satisfies $\frac{2n}{B}(2B - 1)(1 - \frac{2}{v})^n \le 4\tau V^2 e^{-2n/v} \le 4e^{2/v}\tau V^2 e^{-2V\tau} \le 4e^{1/2}\tau V^2 e^{-2V\tau}$ (as $v \ge 4$). So $K_V^{\mathrm{diag}}(n) - \frac{n}{B} = O(V^2 \tau e^{-2V\tau})$ decays exponentially. The rounding term $\frac{n}{B} - 2\tau = -\frac{2B\tau - \lfloor 2B\tau \rfloor}{B}$ does not: it is $0$ when $2B\tau \in \mathbb{Z}$, and for $\tau = 1/3$ and $V \equiv 2 \pmod 3$ we have $V(V-1) \equiv 2 \pmod 3$, so $2B\tau - \lfloor 2B\tau \rfloor = \frac{2}{3}$ and the rounding term is $-\frac{2}{3B}$. Hence the total error is $\frac{1}{B} + O(V^2 \tau e^{-2V\tau})$, and the $1/B$ term cannot be dropped in general. (Revision 2 stated the rate $O(V^2 \tau e^{-2V\tau})$ for the total error; that was wrong and is corrected in Revision 3.)

**Part 4 (Revision 2).** By Theorem 2(3), $\operatorname{Tr}(M^n) - 1 = \sum_{\lambda \ne 1} m_\lambda \lambda^n$, summed over the nontrivial eigenvalues with multiplicity. All of them satisfy $|\lambda| < 1$: for $V = 4$ the largest modulus is $1/\sqrt{3}$, and for $V \ge 5$ it is $1 - \Delta(V) < 1 - \frac{2}{v}$ (Theorem 2(4)). Hence $\sum_n n|\operatorname{Tr}(M^n) - 1| < \infty$, and $\sum_{n \ge 1} n\lambda^n = \lambda/(1 - \lambda)^2$ gives, with $\mu := 1 - \frac{4}{v}$, $a := \frac{V(V-3)}{2}$, $b := \frac{(V-1)(V-2)}{2}$,
$G(V) = \frac{a\mu}{(1-\mu)^2} - \frac{b\mu}{(1+\mu)^2} + (V-1)\sum_{i=1,2}\frac{\lambda_i}{(1-\lambda_i)^2},$
where $\lambda_{1,2}$ are the roots of $\lambda^2 + \frac{4}{v^2}\lambda - \mu$. With $s = \lambda_1 + \lambda_2 = -\frac{4}{v^2}$ and $p = \lambda_1\lambda_2 = -\mu$, the last sum equals $\frac{s - 4p + ps}{(1 - s + p)^2} = \frac{\mu v^4 - 4v}{4V^2}$, using $1 - s + p = \frac{4V}{v^2}$; this is a symmetric function of the roots, so it also holds for the complex pair at $V = 4$. Since $1 - \mu = \frac{4}{v}$, $1 + \mu = \frac{2(v-2)}{v}$ and $2B^2 = \frac{V^2v^2}{2}$, dividing the three terms by $2B^2$ gives the three block contributions stated in Part 4, and adding them gives the closed form of $D(V)$. (This is an identity between rational functions of $v$. The verifier checks it exactly at $V = 4, \dots, 120$, which is more points than the degree requires, and checks $G(V) = \operatorname{Tr}[(M - P)(I - M + P)^{-2}]$ with $P = \frac{1}{2B}\mathbf{1}\mathbf{1}^T$ directly on the matrices for $V = 4, 5, 6$.)

For the bound: $D(V) - \frac{1}{16} = \frac{N(v)}{16v(v-2)^2(v+1)^4}$ with $N(v) = v^6 - 53v^5 + 199v^4 - 187v^3 + 68v^2 - 108v + 32$. For $v \ge 5$, $|N(v)| \le v^6\sum_k |c_k| 5^{k-6} \le 22v^6$, where the $c_k$ are the coefficients of $N$. Also $(v-2) \ge \frac{3v}{5}$ and $(v+1)^4 \ge v^4$, so the denominator is at least $\frac{144}{25}v^7$. Hence $|D(V) - \frac{1}{16}| \le \frac{550}{144\,v} < \frac{4}{v}$.

For the test-function statement, split $K_V^{\mathrm{diag}}(n) = \frac{n}{B} + \frac{n}{B}(\operatorname{Tr}(M^n) - 1)$. The first part gives the Riemann sum $\sum_n \frac{1}{2B}f(\frac{n}{2B})$ of $f(\tau) = 2\tau\hat{h}(\tau)$. Since $f(0) = 0$ and $f$ is $C^1$ with support in $[0, R]$, this sum differs from $\int_0^\infty f$ by at most $\frac{(R+1)\|f'\|_\infty}{2B}$. In the second part write $\hat{h}(\frac{n}{2B}) = \hat{h}(0) + (\hat{h}(\frac{n}{2B}) - \hat{h}(0))$. The $\hat{h}(0)$ term is exactly $\hat{h}(0)D(V)$. Because $|\hat{h}(\frac{n}{2B}) - \hat{h}(0)| \le \|\hat{h}'\|_\infty\frac{n}{2B}$ and $|\operatorname{Tr}(M^n) - 1| \le (2B-1)\rho^n$ with $\rho := 1 - \Delta(V) < 1 - \frac{2}{v}$ ($V \ge 5$), the remainder is at most
$\frac{\|\hat{h}'\|_\infty}{4B^3}(2B-1)\sum_{n \ge 1} n^2\rho^n \le \frac{\|\hat{h}'\|_\infty}{2B^2}\cdot\frac{\rho(1+\rho)}{(1-\rho)^3} < \frac{\|\hat{h}'\|_\infty}{2B^2}\cdot\frac{v^3}{4} = \frac{\|\hat{h}'\|_\infty\, v}{2V^2} < \frac{\|\hat{h}'\|_\infty}{2V}.$
Letting $V \to \infty$ and using $D(V) \to \frac{1}{16}$ gives the limit. $\square$

*Remark (Single-bond bounces and the finite-size number variance; corrected in Revision 2).* Revision 1 claimed here that the single-bond bounce orbits quantitatively explain the finite-size excess of the number variance, and it used the prefactor $1/\pi^2$. Both are withdrawn. For the equal-length ensemble, with $N = 2B$ eigenphases and $\tau_n = n/(2B)$, the number variance of an arc of $L$ mean spacings is
$$\Sigma_V^2(L) = \frac{2}{\pi^2}\sum_{n \ge 1}\frac{1}{2B}\,K_V(n)\,\frac{\sin^2(\pi L\tau_n)}{\tau_n^2},$$
the discrete form of $\Sigma^2(L) = \frac{2}{\pi^2}\int_0^\infty \frac{\sin^2(\pi L\tau)}{\tau^2}K(\tau)\, d\tau$. The prefactor is $2/\pi^2$: with $K \equiv 1$ (independent uniform phases) the classical identity $\sum_{n \ge 1}\sin^2(nx)/n^2 = x(\pi - x)/2$ ($0 \le x \le \pi$) turns the formula into $L(N - L)/N$, which is the exact binomial variance, while $1/\pi^2$ would give half of it. Keeping only the single-bond terms $n = 2m$ of Theorem 4(2) gives
$$\Sigma^2_{\mathrm{1\text{-}bond}}(L, V) = \frac{2}{\pi^2}\sum_{m \ge 1}\frac{1}{2B}\cdot 2q^m\,\frac{\sin^2(\pi L m/B)}{(m/B)^2} \le 2L^2\, W_{\mathrm{1\text{-}bond}}(V) < \frac{L^2}{2V}, \qquad q = \Bigl(1 - \frac{2}{v}\Bigr)^4,$$
using $\sin^2 x \le x^2$. For $L = 10$, a floating-point evaluation of the sum (`_revision/scratch_numvar.py`, kept as evidence; it is not part of the exact certificate) gives $1.27$, $0.71$, $0.37$ and $0.19$ at $V = 32, 64, 128, 256$. The excess $\Sigma^2(10) - 0.909$ in the problem statement's table (#6891) is $1.56$, $1.22$, $0.86$ and $0.51$. The single-bond orbits therefore account for about $81\%$, $58\%$, $43\%$ and $37\%$ of the excess, a share that falls with $V$, and the rest is not explained here. The table was computed with random edge speeds in $[1, 2]$, not with the equal-length ensemble, so the comparison is only indicative. For comparison, inserting the non-ramp part of the diagonal approximation, $\frac{n}{B}(\operatorname{Tr}(M^n) - 1)$, into the same formula gives an excess of about $L^2/8 = 12.5$ that hardly changes with $V$ (scratch values $10.7$, $12.1$, $12.5$, $12.5$). That is far above the table, which is numerical evidence that the off-diagonal terms cancel the short-time mass of Theorem 4(4), as the corrected hypothesis (M1') in Section 7 requires. It is not a proof.

*(Certified over $\mathbb{Q}$ in `verify_certificate.py`: `P10`–`P13`, `P17`–`P20`; negative controls `N09`, `N10`, `N13`–`N16`.)*

---

## 6. Theorem 5 (Vertex-Form Strict Spectral Flow $\Lambda'(k) \prec 0$ and Exact Coupled Heavy-Tailed Distribution on $\mathbb{T}^B$)

**Theorem 5 (Unconditional).** *For every $V \ge 4$ and $\ell \in [1, 2]^B$, let $\Lambda(k)$ be the $V \times V$ real symmetric vertex matrix $\Lambda(k)_{ii} = \sum_{j \ne i} \cot(k\ell_{ij})$, $\Lambda(k)_{ij} = -\csc(k\ell_{ij})$ ($i \ne j$), defined on $\Omega_{\ell} := \mathbb{R} \setminus \bigcup_{e \in \mathcal{E}} \frac{\pi}{\ell_e}\mathbb{Z}$.*
1. *(Strict negative-definiteness of $\Lambda'(k)$)* For every $k \in \Omega_{\ell}$ and every nonzero $c = (c_1, \dots, c_V) \in \mathbb{R}^V \setminus \{0\}$,
   $$\langle c, -\Lambda'(k) c \rangle = \sum_{1 \le i < j \le V} \frac{\ell_{ij}}{\sin^2(k\ell_{ij})} \bigl|c_i - c_j e^{ik\ell_{ij}}\bigr|^2 > 0.$$
   Hence $\Lambda'(k) \prec 0$ on $\Omega_{\ell}$, and all $V$ real eigenvalues $\mu_1(k) \le \cdots \le \mu_V(k)$ of $\Lambda(k)$ are strictly decreasing on every connected component of $\Omega_{\ell}$.
2. *(Exact heavy-tailed distribution and hyperbolic coupling under Haar measure)* Under $\theta \sim \mathrm{Unif}(\mathbb{T}^B)$:
   - The $B$ off-diagonal entries $\Lambda_{ij} = -\csc(\theta_{ij})$ ($i < j$) are i.i.d. symmetric random variables supported on $(-\infty, -1] \cup [1, \infty)$ with exact tail
     $$\mathbb{P}(|\Lambda_{ij}| > t) = \frac{2}{\pi} \arcsin\!\left(\frac{1}{t}\right) \qquad (t \ge 1),$$
     satisfying the exact two-sided bounds $\frac{2}{\pi t} < \mathbb{P}(|\Lambda_{ij}| > t) < \frac{2}{\pi t}\bigl(1 + \frac{1}{2(t^2 - 1)}\bigr)$ for all $t > 1$.
   - Every diagonal entry $\Lambda_{ii} = \sum_{j \ne i} \cot(\theta_{ij})$ is an exact sum of $v = V - 1$ i.i.d. standard Cauchy random variables, hence $\Lambda_{ii} \sim \operatorname{Cauchy}(0, v)$ with density $p_v(x) = \frac{v}{\pi(x^2 + v^2)}$, and $\operatorname{Tr}(\Lambda(\theta)) = 2\sum_{e \in \mathcal{E}} \cot(\theta_e) \sim \operatorname{Cauchy}(0, 2B)$.
   - Every edge $e = \{i, j\}$ satisfies the exact deterministic hyperbolic coupling $\Lambda_{ij}^2 - \cot^2(\theta_{ij}) = 1$, coupling the diagonal and off-diagonal entries of $\Lambda(\theta)$ (unlike an independent $\alpha$-stable Lévy matrix).

### Proof of Theorem 5

**Part 1.** Differentiating $\Lambda(k)$ termwise on $\Omega_{\ell}$ gives
$$(-\Lambda'(k))_{ii} = \sum_{j \ne i} \frac{\ell_{ij}}{\sin^2(k\ell_{ij})}, \qquad (-\Lambda'(k))_{ij} = -\frac{\ell_{ij}\cos(k\ell_{ij})}{\sin^2(k\ell_{ij})} \quad (i \ne j).$$
For any $c \in \mathbb{R}^V$, grouping by undirected edges $\{i, j\}$ yields
$$\langle c, -\Lambda'(k) c \rangle = \sum_{1 \le i < j \le V} \frac{\ell_{ij}}{\sin^2(k\ell_{ij})}\bigl(c_i^2 + c_j^2 - 2 c_i c_j \cos(k\ell_{ij})\bigr) = \sum_{1 \le i < j \le V} \frac{\ell_{ij}}{\sin^2(k\ell_{ij})}\bigl|c_i - c_j e^{ik\ell_{ij}}\bigr|^2.$$
Because $k\ell_{ij} \notin \pi\mathbb{Z}$, we have $|\cos(k\ell_{ij})| < 1$, so $c_i^2 + c_j^2 - 2 c_i c_j \cos(k\ell_{ij}) \ge (1 - |\cos(k\ell_{ij})|)(c_i^2 + c_j^2) > 0$ whenever $(c_i, c_j) \ne (0, 0)$. Hence $\langle c, -\Lambda'(k) c \rangle > 0$ for all $c \ne 0$. Strict monotonicity of each eigenvalue $\mu_r(k)$ follows from the Courant–Fischer min-max theorem: for $k_1 < k_2$ in the same component of $\Omega_{\ell}$, $\Lambda(k_2) - \Lambda(k_1) = \int_{k_1}^{k_2} \Lambda'(k)\, dk \prec 0$, so $\mu_r(k_2) < \mu_r(k_1)$.

**Part 2.** For $\theta \sim \mathrm{Unif}(0, 2\pi)$ and $t \ge 1$, $|\csc\theta| > t \iff |\sin\theta| < 1/t$, which holds on four intervals of length $\arcsin(1/t)$ each, giving $\mathbb{P}(|\Lambda_{ij}| > t) = \frac{4\arcsin(1/t)}{2\pi} = \frac{2}{\pi}\arcsin(1/t)$. Expanding $\arcsin(x) = x + \sum_{n=1}^{\infty} \frac{(2n-1)!!}{(2n)!! (2n+1)} x^{2n+1}$ for $x = 1/t \in (0, 1)$, every coefficient satisfies $0 < \frac{(2n-1)!!}{(2n)!! (2n+1)} \le \frac{1}{2}$ (indeed $\frac{1}{6} \le \frac{1}{2}$ at $n=1$ and the coefficients strictly decrease with $n$). Summing the geometric majorant $\frac{1}{2}\sum_{n=1}^\infty x^{2n+1} = \frac{x^3}{2(1 - x^2)}$ yields
$$x < \arcsin(x) < x + \frac{x^3}{2(1 - x^2)} = x\left(1 + \frac{1}{2(t^2 - 1)}\right).$$
Next, for $\theta \sim \mathrm{Unif}(0, 2\pi)$, $X = \cot\theta$ has CDF $\mathbb{P}(\cot\theta \le x) = \frac{1}{\pi}\operatorname{arccot}(-x) = \frac{1}{2} + \frac{1}{\pi}\arctan x$, which is the standard $\operatorname{Cauchy}(0, 1)$ distribution with characteristic function $\mathbb{E}[e^{it\cot\theta}] = e^{-|t|}$. Since the $v$ edges incident to vertex $i$ have independent phases $\theta_{ij}$, $\Lambda_{ii} = \sum_{j \ne i} \cot\theta_{ij}$ has characteristic function $e^{-v|t|}$, i.e., $\Lambda_{ii} \sim \operatorname{Cauchy}(0, v)$. Similarly $\operatorname{Tr}(\Lambda(\theta)) = 2\sum_{e \in \mathcal{E}} \cot\theta_e$ has characteristic function $e^{-2B|t|}$. Finally, $\Lambda_{ij}^2 - \cot^2\theta_{ij} = \csc^2\theta_{ij} - \cot^2\theta_{ij} = 1$ identically. $\square$

*(Certified over $\mathbb{Q}$ in `verify_certificate.py`: `P14`, `P15`; negative controls `N11`, `N12`.)*

---

## 7. Theorem 6 (Conditional Reduction to the Full PC-90848 Task and Milestone; Part 2 corrected in Revision 2)

We state the analytic hypotheses that separate Theorems 1–5 from the full `PC-90848` Task and Milestone.

**Remaining open hypotheses.**
- **(A1) [Equal-length unitary-ensemble GOE universality]:** For the equal-length unitary ensemble $U(\phi) = D(\phi) S$ with $\phi \sim \mathrm{Unif}(\mathbb{T}^B)$, for every $f \in C_c(\mathbb{R}; [0, \infty))$,
  $$\lim_{V \to \infty} \Phi_{V, \mathbf{1}}(f) = \Phi_{\mathrm{GOE}}(f).$$
- **(A2) [Uniform speed-perturbation stability on $[1,2]^B$]:** For every $f \in C_c(\mathbb{R}; [0, \infty))$,
  $$\lim_{V \to \infty} \sup_{\ell \in [1, 2]^B} \bigl|\Phi_{V, \ell}(f) - \Phi_{V, \mathbf{1}}(f)\bigr| = 0.$$
- **(M1') [Integrated form factor, speed stability and test-function extension; replaces (M1) of Revision 1]:** For every real even $h \in \mathcal{S}(\mathbb{R})$ with $\hat{h} \in C_c^\infty(\mathbb{R})$:
  - **(a)** $\displaystyle \lim_{V \to \infty}\frac{1}{2B}\sum_{n=1}^{\infty}\hat{h}\Bigl(\frac{n}{2B}\Bigr) K_V(n) = \int_0^\infty \hat{h}(\tau) K_{\mathrm{GOE}}(\tau)\, d\tau$, where $K_{\mathrm{GOE}}(\tau) = 2\tau - \tau\ln(1 + 2\tau)$ for $0 \le \tau \le 1$ and $K_{\mathrm{GOE}}(\tau) = 2 - \tau\ln\frac{2\tau + 1}{2\tau - 1}$ for $\tau > 1$;
  - **(b)** speed-perturbation stability of the energy-averaged two-level correlation on $[1,2]^B$ (for each such $h$, the tested two-level correlation of $H_{V,\ell}$ differs from that of the equal-length ensemble by $o(1)$ uniformly in $\ell \in [1,2]^B$), as in Revision 1;
  - **(c)** the passage from such band-limited $h$ to the Milestone's continuous compactly supported test functions $g(x, y)$, for example through uniform local bounds on the two-level correlation measures. Revision 1 used this step without listing it; it is now stated as a hypothesis.

*Relation to the diagonal approximation and the short-time condition.* By Theorem 4(4), (a) is equivalent to the off-diagonal statement
$$\lim_{V \to \infty}\frac{1}{2B}\sum_{n=1}^{\infty}\hat{h}\Bigl(\frac{n}{2B}\Bigr)\bigl(K_V(n) - K_V^{\mathrm{diag}}(n)\bigr) = \int_0^\infty \hat{h}(\tau)\bigl(K_{\mathrm{GOE}}(\tau) - 2\tau\bigr)\, d\tau - \frac{\hat{h}(0)}{16}.$$
Revision 1's (M1) had this statement without the $-\hat{h}(0)/16$ term. Together with Theorem 4(4) it would give $\frac{1}{2B}\sum_n \hat{h}(\frac{n}{2B})K_V(n) \to \int_0^\infty \hat{h}K_{\mathrm{GOE}} + \frac{\hat{h}(0)}{16}$. That is a pair correlation whose tested integral differs from the GOE value by $\hat{h}(0)/8$, so the old (M1) could not imply the Milestone. Because $K_V(n) = \frac{1}{2B}\mathbb{E}|\operatorname{Tr}U^n|^2 \ge 0$, (a) also implies the short-time condition
$$\lim_{\varepsilon \downarrow 0}\limsup_{V \to \infty}\frac{1}{2B}\sum_{1 \le n \le \varepsilon B} K_V(n) = 0.$$
To see this, take an even $\hat{h} \in C_c^\infty$ with $0 \le \hat{h} \le 1$, $\hat{h} = 1$ on $[0, \varepsilon/2]$ and support in $[-\varepsilon, \varepsilon]$. Then the sum is at most $\frac{1}{2B}\sum_n \hat{h}(\frac{n}{2B})K_V(n) \to \int_0^\varepsilon \hat{h}K_{\mathrm{GOE}} \le \int_0^\varepsilon 2\tau\, d\tau = \varepsilon^2$, using $K_{\mathrm{GOE}}(\tau) \le 2\tau$ on $[0, 1]$. The diagonal part of the same sum tends to $\frac{1}{16} + O(\varepsilon^2)$, because the part of $G(V)$ with $n > \varepsilon B$ is at most $\sum_{n > \varepsilon B} n(2B)\rho^n/(2B^2)$, which tends to $0$ since $\rho^{\varepsilon B} \le e^{-\varepsilon V}$. So under (a) the off-diagonal short-time mass satisfies $\lim_{\varepsilon \downarrow 0}\limsup_{V}\bigl|\frac{1}{2B}\sum_{n \le \varepsilon B}(K_V(n) - K_V^{\mathrm{diag}}(n)) + \frac{1}{16}\bigr| = 0$. A correct short-time condition must therefore require the off-diagonal terms to cancel the diagonal short-time mass $\frac{1}{16}$, not to be negligible. Revision 1's "uniform $L^1$-control of the multi-bond microscopic tail on $1 \le n \le \varepsilon B$" is replaced by this.

**Theorem 6 (Conditional reduction).**
1. *(Equivalence for the full Task)* The full `PC-90848` Task holds **if and only if** both **(A1)** and **(A2)** hold. Conversely, if **(A1)** fails for a single $f \in C_c(\mathbb{R}; [0, \infty))$, then there exists a sequence of admissible length vectors $(\ell^{(V)})_{V \ge 4}$ in $[1, 2]^B$ refuting the `PC-90848` Task for the same $f$.
2. *(Reduction of the Milestone; corrected in Revision 2)* Hypothesis **(M1')(a)** implies, for the equal-length ensemble $U(\phi) = D(\phi)S$, that $\int_{\mathbb{R}} h(r)(R_{2,V}(r) - 1)\, dr \to \int_{\mathbb{R}} h(r)(R_2(r) - 1)\, dr$ for every real even $h$ with $\hat{h} \in C_c^\infty(\mathbb{R})$. Together with **(M1')(b)** and **(M1')(c)**, it implies the `PC-90848` Milestone. Theorem 6(2) of Revision 1, stated with the old (M1), is withdrawn.

### Proof of Theorem 6

**Part 1.** Suppose **(A1)** and **(A2)** hold. For any sequence $(\ell^{(V)})_{V \ge 4}$ of admissible length vectors in $[1, 2]^B$ and any $f \in C_c(\mathbb{R}; [0, \infty))$, the triangle inequality gives
$$\bigl|\Phi_{V,\ell^{(V)}}(f) - \Phi_{\mathrm{GOE}}(f)\bigr| \le \sup_{\ell \in [1,2]^B} \bigl|\Phi_{V,\ell}(f) - \Phi_{V,\mathbf{1}}(f)\bigr| + \bigl|\Phi_{V,\mathbf{1}}(f) - \Phi_{\mathrm{GOE}}(f)\bigr| \xrightarrow{V \to \infty} 0.$$
Conversely, suppose the full Task holds for every admissible sequence $(\ell^{(V)})$. By Theorem 3(2), $\ell \mapsto \Phi_{V,\ell}(f)$ is continuous on $[1, 2]^B$, and admissible vectors are dense in $[1, 2]^B$ (their complement is a countable union of proper rational hyperplanes, which has Lebesgue measure zero and empty interior).
- Choosing admissible $\ell^{(V)} \in [1, 2]^B$ with $|\Phi_{V,\ell^{(V)}}(f) - \Phi_{V,\mathbf{1}}(f)| < 1/V$ yields $\Phi_{V,\mathbf{1}}(f) \to \Phi_{\mathrm{GOE}}(f)$, proving **(A1)**.
- Choosing admissible $\tilde{\ell}^{(V)} \in [1, 2]^B$ within $1/V$ of $\sup_{\ell \in [1,2]^B} |\Phi_{V,\ell}(f) - \Phi_{V,\mathbf{1}}(f)|$ gives $|\Phi_{V,\tilde{\ell}^{(V)}}(f) - \Phi_{V,\mathbf{1}}(f)| \le |\Phi_{V,\tilde{\ell}^{(V)}}(f) - \Phi_{\mathrm{GOE}}(f)| + |\Phi_{V,\mathbf{1}}(f) - \Phi_{\mathrm{GOE}}(f)| \to 0$, proving **(A2)**.
The contrapositive for refuting **(A1)** follows identically by picking admissible $\ell^{(V)}$ with $|\Phi_{V,\ell^{(V)}}(f) - \Phi_{V,\mathbf{1}}(f)| < 1/V$.

**Part 2.** For the equal-length ensemble $U(\phi)$, which by Theorem 3 represents the energy average at equal speeds, the unfolded two-level cluster function $R_{2,V}(r) - 1$ has the standard discrete Fourier representation in terms of $K_V(n)$ at $\tau_n = n/(2B)$ with step $1/(2B)$. For any real even $h$ with $\hat{h} \in C_c^\infty(\mathbb{R})$,
$$\int_{\mathbb{R}} h(r) (R_{2,V}(r) - 1)\, dr = \frac{1}{B} \sum_{n=1}^{\infty} \hat{h}\!\left(\frac{n}{2B}\right) \bigl(K_V(n) - 1\bigr) + o(1).$$
This identity is used as in Revision 1 and is not machine-checked. Since $\frac{1}{B}\sum_n \hat{h}(\frac{n}{2B}) \to 2\int_0^\infty \hat{h} = \int_{\mathbb{R}}\hat{h}$ (a Riemann sum), (M1')(a) gives the limit $2\int_0^\infty \hat{h}(\tau)(K_{\mathrm{GOE}}(\tau) - 1)\, d\tau = \int_{\mathbb{R}} \hat{h}(\tau)(K_{\mathrm{GOE}}(|\tau|) - 1)\, d\tau$, which equals $\int h(r)(R_2(r) - 1)\, dr$ because $K_{\mathrm{GOE}} - 1$ is the Fourier transform of the GOE cluster function $R_2 - 1$. Hypothesis (M1')(b) carries this to every admissible sequence $(\ell^{(V)}) \subset [1,2]^B$, and (M1')(c) carries it to the Milestone's test functions. The diagonal/off-diagonal split is not used in this implication. Theorem 4(3)–(4) instead show what (a) demands of the off-diagonal terms (see the relation above). $\square$

### Why (A1) and (M1') remain open
Theorem 2 shows that $K_V$ sits at the critical scaling boundary $B^2 \Delta(V)^2 / r(V) \to 1$ with $r(V) = 2B - 1$ slow modes and bounce probability $(1 - 2/v)^2 \to 1$; as the problem statement already notes, neither the quadratic massive-mode treatment of Gnutzmann–Altland (2004, 2005) nor the finite-gap, bounded-bounce supersymmetric derivation of Pluhař–Weidenmüller (2014, 2015) applies to $K_V$. Theorem 4(4) adds a concrete requirement: the off-diagonal pairs must cancel the diagonal short-time mass $\frac{1}{16}$, which is carried by the $\frac{V(V-3)}{2}$-fold eigenvalue $1 - \frac{4}{v}$ at $n$ of order $V$. Closing **(A1)** or **(M1')** would need non-perturbative control of the $2B - 1$ slow modes, or a loop-equation or local-law argument for the vertex matrix $\Lambda(\theta)$ of Theorem 5. We do not supply either.

---

## 8. Summary of Certified Checks (`verify_certificate.py`)

| Check ID | Type | Statement verified (exact rational arithmetic over $\mathbb{Q}$) |
|---|---|---|
| `P01` | Positive | $S = \frac{2}{v} E_{\mathrm{out}} E_{\mathrm{in}}^T - J$ and $S^T S = S S^T = I_{2B}$ for $V = 4, 5, 6$ |
| `P02` | Positive | $J^2 = I$, $J^T = J$, $(JS)^T = JS$, $J S J = S^T$ for $V = 4, 5, 6$ |
| `P03` | Positive | $\det(I_{2B} - D(z) S) = v^{-V}\prod_e(1 - z_e^2)\det\tilde{\Lambda}(z)$ over $\mathbb{Q}$ for $V = 4, 5, 6$ |
| `P04` | Positive | $M = (1 - \frac{4}{v})J + \frac{4}{v^2} E_{\mathrm{out}} E_{\mathrm{in}}^T$ and doubly stochasticity for $V = 4, 5, 6$ |
| `P05` | Positive | Exact $\operatorname{Tr}(M^n)$ ($n = 1..6$) and multiplicity sum $2B$ for $V = 4, 5, 6$ |
| `P06` | Positive | $V = 4$ complex-conjugate gap ($|\lambda|^2 = 1/3$) and $V = 5$ uniform rank-5 spectrum |
| `P07` | Positive | Sharp gap bounds $\frac{2}{v} + \frac{4}{v^3} < \Delta(V) \le \frac{2}{v} + \frac{16}{v^3}$ for all $V = 5..200$ |
| `P08` | Positive | Critical scaling $B^2 \Delta^2/(2B-1) \to 1$, $B\Delta > V$, bounce $\to 1$ up to $V = 500$ |
| `P09` | Positive | Exact $\operatorname{Tr}(L) = 2\mathcal{L}$ and uniform Weyl/window counting bounds for $V = 4, 5, 6$ |
| `P10` | Positive | Direct walk enumeration vs closed formulas for $K_V(1), K_V(2), K_V(3)$ ($V = 4, 5$) |
| `P11` | Positive | Direct walk enumeration vs 3-class formula for $K_V(4)$ ($K_4(4) = 4354/6561$, $K_5(4) = 37/128$) |
| `P12` | Positive | Exact single-bond weight $W_{\mathrm{1\text{-}bond}}(V) = \frac{(v-2)^4}{4Vv(v-1)(v^2-2v+2)} \sim \frac{1}{4V}$ up to $V = 256$ |
| `P13` | Positive | Exponential part only: $|K_V^{\mathrm{diag}}(n) - n/B| \le \frac{2n}{B}(2B-1)(1 - \frac{2}{v})^n$, bound $< 10^{-6}$ at $V = 45, \tau = 1/4$ (there $2B\tau = 495 \in \mathbb{Z}$, so the rounding term is $0$); not a bound on $|K_V^{\mathrm{diag}}(n) - 2\tau|$ in general (Revision 3) |
| `P14` | Positive | Strict negative-definiteness $-\Lambda'(k) \succ 0$ via Sylvester minors and quadratic identity |
| `P15` | Positive | Hyperbolic coupling $\Lambda_{ij}^2 - \cot^2\theta_{ij} = 1$ and $\arcsin(1/t)$ rational tail bracket |
| `P16` | Positive | Speed-simplex bounds $\frac{1}{2B} \le \frac{\ell_e}{\mathcal{L}} \le \frac{2}{B}$ for conditional reduction |
| `P17` | Positive | Theorem 4(4): $G(V) = \operatorname{Tr}[(M-P)(I-M+P)^{-2}]$ for $V = 4,5,6$; block contributions and closed form of $D(V)$ for $V = 4..120$; $|D(V) - \frac{1}{16}| < \frac{4}{v}$ for $V = 6..3000$ |
| `P18` | Positive | Number-variance prefactor $2/\pi^2$: with $K \equiv 1$ it reproduces the exact binomial variance $L(N-L)/N$ ($N = 2..12$) |
| `P19` | Positive | $\Sigma^2_{\mathrm{1\text{-}bond}} \le 2L^2 W_{\mathrm{1\text{-}bond}}(V) < L^2/(2V)$ for $V = 5..512$; at $L = 10$ the bound is $< 1.33$ ($V = 32$) and $< 0.2$ ($V = 256$) |
| `P20` | Positive | Theorem 4(3), Revision 3: exact split $K_V^{\mathrm{diag}}(n) - 2\tau = (\frac{n}{B} - 2\tau) + \frac{n}{B}(\operatorname{Tr}M^n - 1)$ with rounding term in $(-\frac{1}{B}, 0]$ (zero iff $2B\tau \in \mathbb{Z}$) and the exponential bound on the second term, for $V = 5..30$, $\tau \in \{\frac14, \frac13, \frac12, 1\}$; rounding term $= -\frac{2}{3B}$ at $\tau = \frac13$ iff $V \equiv 2 \pmod 3$; exact error at $V = 32, 62$ within $10^{-6}$ of $-\frac{2}{3B}$ ($|{\rm error}| \in (1.34, 1.35) \times 10^{-3}$ at $V = 32$) |
| `N01`–`N12` | Negative | 12 sharp negative controls refuting perturbed $S$, wrong sign, missing $J$, missing $v^{-V}$, real roots at $V=4$, $\Delta \le 2/v$, Gnutzmann–Altland divergence, bounce $< 0.99$, missing walk classes in $K_4(4)$, $K_V(2) \to 0$, $+\Lambda' \succ 0$, and independent hyperbolic violation |
| `N13` | Negative | Old (M1) / Theorem 6(2) of Revision 1: the diagonal short-time mass is not negligible ($D(V) > 1/17$ and $> 50\,W_{\mathrm{1\text{-}bond}}(V)$ for $V = 256, 1000, 3000$) |
| `N14` | Negative | Old Remark: the single-bond bound $2L^2 W_{\mathrm{1\text{-}bond}}$ is below half of the $V = 256$ table excess minus one standard error |
| `N15` | Negative | Old prefactor $1/\pi^2$ gives half the binomial variance |
| `N16` | Negative | Old Theorem 4(3) rate (Revision 2): $|K_V^{\mathrm{diag}}(\lfloor 2B\tau \rfloor) - 2\tau| = O(V^2\tau e^{-2V\tau})$ is rejected; at $\tau = 1/3$, $V = 32, 62, 122$ the error divided by $V^2\tau e^{-2V\tau}$ exceeds $10^3$, $10^{10}$, $10^{25}$ ($e^{-x} \le 1/T_{400}(x)$, exact Taylor partial sum) |
