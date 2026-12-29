# Certified Proofs for PC-91231 (Partial Progress on Six-Call Qutrit Gate Transposition)

*Revision 2 (2026-12-29). See [REVISIONS.md](REVISIONS.md) for the changes.*

## 1. Problem Setup and Exact Conventions

Let $d = 3$ and let $U \in \mathrm{SU}(3)$ be an unknown qutrit unitary. The target channel is the exact transposition channel
$$\mathcal{T}_U(\rho) = U^\top \rho \,\overline{U},$$
with Choi matrix $J(\Lambda) = \sum_{i,j=0}^2 |i\rangle\langle j| \otimes \Lambda(|i\rangle\langle j|)$ and average process fidelity
$$F(U) = \frac{1}{9}\mathrm{Tr}\!\left[J(\Phi_U)J(\mathcal{T}_U)\right], \qquad F_{\mathrm{avg}} = \int_{\mathrm{SU}(3)} F(U)\,dU.$$
Since $J(\mathcal{T}_{e^{i\theta}U}) = J(\mathcal{T}_U)$ and $J(\mathcal{U}_{e^{i\theta}U}) = J(\mathcal{U}_U)$, any $n$-call quantum comb implementing $\mathcal{T}_U$ on $\mathrm{SU}(3)$ has the exact same Haar average fidelity over $\mathrm{U}(3)$.

A deterministic fixed-causal-order $n$-call quantum circuit (quantum comb) with arbitrary finite-dimensional memory, known channels, measurements with feed-forward, and discarding of systems is represented by a positive semidefinite Choi matrix $C \in \mathrm{End}(\mathcal{H}_P \otimes \mathcal{H}_{I_1} \otimes \mathcal{H}_{O_1} \otimes \cdots \otimes \mathcal{H}_{I_n} \otimes \mathcal{H}_{O_n} \otimes \mathcal{H}_F)$ satisfying the recursive causal constraints
$$\mathrm{Tr}_F(C) = C_n \otimes I_{O_n}, \qquad \mathrm{Tr}_{I_i}(C_i) = C_{i-1} \otimes I_{O_{i-1}} \quad (i = 2, \dots, n), \qquad \mathrm{Tr}_{I_1}(C_1) = I_P,$$
where $\dim \mathcal{H}_P = \dim \mathcal{H}_F = \dim \mathcal{H}_{I_i} = \dim \mathcal{H}_{O_i} = 3$. Write $\mathcal{A}_{\mathrm{comb}} = C_{\mathrm{depol}} + \mathcal{L}_{\mathrm{comb}}$ for this affine subspace, with $C_{\mathrm{depol}} = 3^{-(n+1)} I$.

### Relation to the earlier solution in #11824
The earlier accepted submission of Huai-Ming Yu, Physics Commons [#11824](https://github.com/OpenRSI-Foundation/physics-commons/issues/11824), already shows that no deterministic fixed-order circuit with six or fewer calls transposes an unknown qutrit gate exactly: its Theorem 1 gives $F^*_{6,3} \le 1999/2000 < 1$, its Theorem 2 gives an exact seven-call circuit, and its Theorem 3 encloses the optimal six-call fidelity in $(0.998243014,\,0.998243016)$. This package does not claim to settle the six-call question. The impossibility statements for parallel and small-$n$ circuits below are, as impossibility statements, implied by #11824.

Compared with the written proof of #11824, which reduces and certifies fidelity optima, this package adds the following:
- the sharp bound $a_2 \ge 2/3$ on the second-call antisymmetric differential response, with an explicit one-preparation-call circuit attaining it;
- exact certificates for the small-$n$ sequential values $F^*_{1,3}=2/9$ and $F^*_{2,3}=11/27$, and the rational dual upper bound $F^*_{3,3}\le 5082161/8100000$;
- an exact evaluation of the known parallel formula at $n=6$, giving $(4+\sqrt{3})/9$.

No broader priority claim is made for these complementary statements.

---

## 2. Theorem 1: Sharp Second-Call Antisymmetric Differential Response Bound

### Statement (Theorem 1)
Let a deterministic fixed-causal-order $n$-call circuit implement $\mathcal{T}_U$ exactly for every $U \in \mathrm{SU}(3)$. By purifying all internal channels, measurements, and discarded environments into a finite ancillary space $\mathcal{H}_A$, write the unitary circuit as $C(U) = G_n (U \otimes I_A) G_{n-1} \cdots (U \otimes I_A) G_0$ with prefix isometries $V_s(U) : \mathcal{H}_S \to \mathcal{H}_{I_s} \otimes \mathcal{H}_A$ through the $s$-th call, and define the $s$-th query differential CP map $\Lambda_U^{(s)}(H) = V_s(U)^\dagger (H \otimes I_A) V_s(U)$ and its Haar-averaged antisymmetric response
$$a_s := \int_{\mathrm{SU}(3)} \mathrm{Tr}\!\left[\Pi_{\mathrm{antisym}} \,\mathrm{Choi}(\Lambda_U^{(s)})\right] dU \ge 0, \qquad \Pi_{\mathrm{antisym}} = \frac{1}{2}(I_{9} - \mathrm{SWAP}_{3,3}).$$
Then:
1. $\sum_{s=1}^n a_s = n - 4$ and $a_1 = 1$.
2. **(General sharp bound)** Over all deterministic 2-call prefixes (arbitrary finite ancillary dimension),
   $$a_2 \ge \frac{2}{3},$$
   and this bound is sharp (attained by an explicit $\mathrm{U}(3) \times \mathrm{U}(3)$-invariant 2-slot comb). Consequently $a_1 + a_2 \ge \frac{5}{3}$, raising the 2-call analytic lower bound of Odake, Yoshida, and Murao [1] from $n \ge \frac{21}{4} = 5.25$ to $n \ge \frac{17}{3} = 5.\overline{6}$, and forcing the exact remaining budget
   $$a_3 + a_4 + a_5 + a_6 \le \frac{1}{3}$$
   for a hypothetical exact 6-call circuit. Such a circuit is excluded by #11824, so this six-call budget is only a conditional consequence of the sum rule.
3. **(One-preparation-call branch)** If Call 1 is a preparation call independent of the data qutrit (as in the $(p=1, q=5)$ architecture singled out in PC-91231), the same bound
   $$a_2 \ge \frac{2}{3}$$
   holds and remains sharp. The equality comb of part 2 is realized by an explicit circuit that feeds Call 1 half of a maximally entangled pair, independently of the data. Thus restricting to this branch does not improve the lower bound. The former claims $a_2 \ge 7/8$ and $a_3+a_4+a_5+a_6 \le 1/8$ for this branch are withdrawn.

### Proof
Differentiating the exact unitary identity $C(U)(I_S \otimes |0\rangle_A) = U^\top \otimes |c_{\mathrm{out}}(U)\rangle_A$ along $U_\epsilon = e^{i\epsilon H} U$ ($H \in \mathfrak{su}(3)$) as in Odake--Yoshida--Murao [1] and Chen [2, Sec. S4] yields
$$\sum_{s=1}^n \mathrm{Choi}(\Lambda_U^{(s)}) = \mathrm{SWAP}_{3,3} + F(U)^\top \otimes I_3, \qquad \mathrm{Tr}(F(U)) = n - 1.$$
Taking the trace against $\Pi_{\mathrm{antisym}}$ gives, at every $U \in \mathrm{SU}(3)$,
$$\sum_{s=1}^n \mathrm{Tr}\!\left[\Pi_{\mathrm{antisym}} \mathrm{Choi}(\Lambda_U^{(s)})\right] = -3 + \frac{3-1}{2}\mathrm{Tr}(F(U)) = n - 4.$$
Averaging over $U \in \mathrm{SU}(3)$ gives $\sum_{s=1}^n a_s = n - 4$. For $s=1$, $V_1(U) = (U \otimes I_A) G_0 (I_S \otimes |0\rangle_A)$, and the first-order Haar integral $\int U M U^\dagger dU = \frac{1}{3}\mathrm{Tr}(M) I_3$ gives $\mathbb{E}_U[\mathrm{Choi}(\Lambda_U^{(1)})] = \frac{1}{3} I_9$, hence $a_1 = \frac{1}{3}\mathrm{Tr}(\Pi_{\mathrm{antisym}}) = 1$.

For $s=2$, let $C^{(2)} \in \mathrm{End}(\mathcal{H}_P \otimes \mathcal{H}_{I_1} \otimes \mathcal{H}_{O_1} \otimes \mathcal{H}_{I_2})$ be the reduced Choi matrix of the 2-slot prefix comb (tracing out the ancilla after Call 2). It satisfies $C^{(2)} \succeq 0$, $\mathrm{Tr}_{I_2}(C^{(2)}) = C^{(1)} \otimes I_{O_1}$, and $\mathrm{Tr}_{I_1}(C^{(1)}) = I_P$. Using $\mathrm{Tr}(\Pi_{\mathrm{antisym}} |X^\dagger\rangle\rangle\langle\langle X^\dagger|) = \frac{1}{2}(\|X\|_F^2 - \mathrm{Tr}(X X^*))$ and the exact second-order $\mathrm{U}(3)$ Weingarten formula
$$\mathbb{E}_U[U_{a_1 b_1} U_{a_2 b_2} U^*_{c_1 d_1} U^*_{c_2 d_2}] = \frac{1}{8}\Big(\delta_{a_1 c_1}\delta_{a_2 c_2}\delta_{b_1 d_1}\delta_{b_2 d_2} + \delta_{a_1 c_2}\delta_{a_2 c_1}\delta_{b_1 d_2}\delta_{b_2 d_1} - \frac{1}{3}\delta_{a_1 c_1}\delta_{a_2 c_2}\delta_{b_1 d_2}\delta_{b_2 d_1} - \frac{1}{3}\delta_{a_1 c_2}\delta_{a_2 c_1}\delta_{b_1 d_1}\delta_{b_2 d_2}\Big),$$
we obtain $a_2 = \frac{1}{2}(3 - \mathrm{Tr}(W_2^\top C^{(2)}))$ where $W_2$ commutes with $(\overline{V}_P \otimes V_{O_1}) \otimes (H_{I_1} \otimes H_{I_2})$ for all $V, H \in \mathrm{U}(3)$. By twirling $C^{(2)}$ over this compact symmetry group without changing $a_2$ or the comb constraints, we may restrict $C^{(2)}$ to the 4-dimensional commutant $A^3_{1,1}(P, O_1) \otimes \mathbb{C}[S_2](I_1, I_2)$ spanned by the minimal central projectors:
- $F_0 = \frac{1}{3}|\Phi^+\rangle\langle\Phi^+|$ (dim $1$) and $F_{\mathrm{adj}} = I_9 - F_0$ (dim $8$) on $(P, O_1)$;
- $E_{\mathrm{sym}} = \frac{1}{2}(I_9 + \mathrm{SWAP})$ (dim $6$) and $E_{\mathrm{anti}} = \frac{1}{2}(I_9 - \mathrm{SWAP})$ (dim $3$) on $(I_1, I_2)$.

Writing $C^{(2)} = \sum_{\lambda \in \{0, \mathrm{adj}\}, \mu \in \{\mathrm{sym}, \mathrm{anti}\}} c_{\lambda, \mu} (F_\lambda / d_\lambda) \otimes (E_\mu / d_\mu)$ with $c_{\lambda, \mu} \ge 0$, the unique $\mathrm{U}(3) \times \mathrm{U}(3)$-invariant 1-slot comb is $C^{(1)} = \frac{1}{3} I_P \otimes I_{I_1}$, so $\mathrm{Tr}_{I_2}(C^{(2)}) = \frac{1}{3} I_{P, O_1, I_1}$ reduces to the two linear equations
$$c_{0,\mathrm{sym}} + c_{0,\mathrm{anti}} = 1, \qquad c_{\mathrm{adj},\mathrm{sym}} + c_{\mathrm{adj},\mathrm{anti}} = 8.$$
Direct exact computation (verified in `verify_certificate.py`) gives the four Weingarten inner products
$$\mathrm{Tr}(W_2^\top C^{(2)}) = \frac{1}{3} c_{0,\mathrm{sym}} - \frac{1}{3} c_{0,\mathrm{anti}} + \frac{1}{12} c_{\mathrm{adj},\mathrm{sym}} + \frac{1}{6} c_{\mathrm{adj},\mathrm{anti}}.$$
With LP dual multipliers $y_0 = \frac{1}{3}, y_{\mathrm{adj}} = \frac{1}{6}$,
$$\mathrm{Tr}(W_2^\top C^{(2)}) \le 1 \cdot \frac{1}{3} + 8 \cdot \frac{1}{6} = \frac{5}{3},$$
attained uniquely at $(c_{0,\mathrm{sym}}, c_{0,\mathrm{anti}}, c_{\mathrm{adj},\mathrm{sym}}, c_{\mathrm{adj},\mathrm{anti}}) = (1, 0, 0, 8)$. Thus $a_2 = \frac{1}{2}(3 - \mathrm{Tr}(W_2^\top C^{(2)})) \ge \frac{2}{3}$.

**Realization in the one-preparation-call branch.** Grouping the factors as $(P, O_1)\otimes(I_1,I_2)$, the equality comb is
$$C^{(2)}_* = F_0 \otimes \frac{E_{\mathrm{sym}}}{6} + F_{\mathrm{adj}} \otimes \frac{E_{\mathrm{anti}}}{3}.$$
Since $\mathrm{Tr}_{I_2}E_{\mathrm{sym}}=2I_3$ and $\mathrm{Tr}_{I_2}E_{\mathrm{anti}}=I_3$,
$$\mathrm{Tr}_{I_2}C^{(2)}_*=(F_0+F_{\mathrm{adj}})\otimes\frac{I_{I_1}}{3}=\frac13 I_{P,O_1,I_1}.$$
Store the data in a memory register $D$ and prepare an entangled pair $A,I_1$:
$$G_0|p\rangle=|p\rangle_D\otimes\frac{1}{\sqrt{3}}\sum_{k=0}^{2}|k\rangle_A|k\rangle_{I_1}.$$
Call 1 acts only on $I_1$, independently of the data. Let $|\alpha\rangle=3^{-1/2}\sum_{r=0}^{2}|r,r\rangle_{P,O_1}$ and introduce memory states in two orthogonal sectors, labelled $+(u,v)$ and $-(a,b,u,v)$ for $a,b,u,v\in\{0,1,2\}$. Define
$$|\Psi^+_{uv}\rangle=\frac{1}{\sqrt6}\,|\alpha\rangle_{P,O_1}\otimes E_{\mathrm{sym}}|u,v\rangle_{I_1,I_2},$$
$$|\Psi^-_{abuv}\rangle=\frac{1}{\sqrt3}\,F_{\mathrm{adj}}|a,b\rangle_{P,O_1}\otimes E_{\mathrm{anti}}|u,v\rangle_{I_1,I_2}.$$
For any orthogonal projector $\Pi$, $\sum_z\Pi|z\rangle\langle z|\Pi=\Pi$, so the sum of $|\Psi_m\rangle\langle\Psi_m|$ over these memory labels is exactly $C^{(2)}_*$. Set
$$G_1|p,k,o\rangle=\sqrt3\sum_{j,m}\langle p,k,o,j|\Psi_m\rangle\,|j\rangle_{I_2}\otimes|m\rangle,$$
where $|p,k,o\rangle$ labels $D,A,O_1$ and the bra is ordered as $(P,I_1,O_1,I_2)$. The inner products of the columns of $G_1$ are $3\,\mathrm{Tr}_{I_2}C^{(2)}_*=I$, so $G_1$ is a fixed isometry. Hence this circuit realizes $C^{(2)}_*$ and has $a_2=2/3$. The verifier also computes this value directly from the Haar average of the circuit amplitudes.

**Extension to an exact circuit.** This prefix can be extended to an exact transposition circuit with finitely many forward calls. By Chen [2, Corollary 2], $U^\dagger$ can itself be implemented exactly using forward calls to $U$. Apply this to the output of Call 2, invert the processing isometry $G_1$ (extended to a fixed unitary), and apply $U^\dagger$ to the output of Call 1. This restores the original data. Then run an exact seven-call transposition circuit [2, Theorem 1]. The second-call response is determined by the prefix and remains $2/3$.

**Source of the withdrawn argument.** The previous argument set the slices in [1, Eq. (B21)] to $Q^{(1)}_k=\alpha_k I_3$. These slices map the data qutrit to the qutrit entering Call 1 [1, Eq. (A7)], so this form describes the data going directly into Call 1, up to prepared ancillas. For the preparation above, the slice to memory $(D=d,A=k)$ is instead $3^{-1/2}|k\rangle\langle d|$, a rank-one matrix. Thus the calculation leading to $7/8$ does not apply to preparation calls. For comparison, sending the data directly through two successive calls gives $a_2=7/8$. $\square$

*(Remark on prefix-only barrier: Numerically solving the $\mathrm{U}(3) \times \mathrm{U}(3)$-reduced 3-slot prefix SDP suggests $\min(a_2 + a_3) = \frac{2}{3}$ with $a_3 = 0$. This numerical observation is not certified here. It indicates a limitation of the present prefix-only differential bounds; exact six-call impossibility was established separately in #11824.)*

---

## 3. Theorem 2: Exact Sequential Transposition Optima ($n = 1, 2$) and Certified Algebraic Dual Bound ($n = 3$)

### Statement (Theorem 2)
Let $F^*_{n,3}$ denote the maximum Haar-average process fidelity for deterministic fixed-causal-order $n$-call qutrit transposition over $\mathrm{SU}(3)$. Then:
1. $F^*_{1,3} = \frac{2}{9}$ (exact primal and dual certificates over $\mathbb{Q}$).
2. $F^*_{2,3} = \frac{11}{27}$ (exact primal certificate over $\mathbb{Q}$ and exact dual certificate over $\mathbb{Q}(\sqrt{2})$ with denominator $9$, proving the exact closed-form value behind the numerical entry $0.407407(3)$ in [3, Table 2]).
3. $F^*_{3,3} \le \frac{5082161}{8100000} < \frac{628}{1000} < 1$ (certified by an exact projected rational dual certificate verified strictly positive definite over $K = \mathbb{Q}(\sqrt{2}, \sqrt{3}, \sqrt{5})$ via exact $\mathrm{LDL}^\top$).

### Proof
By [3, Appendix B.1], the optimal comb $C$ commutes with $(V^{\otimes n}_{I^n} \otimes \overline{V}_F) \otimes (\overline{U}_P \otimes U^{\otimes n}_{O^n})$ for all $U, V \in \mathrm{U}(3)$. Expanding in the Gelfand--Tsetlin matrix units $(E^\lambda_{S S'}/d_\lambda) \otimes (\widetilde{E}^\mu_{Q Q'}/d_\mu)$ adapted to the Bratteli diagrams $B_L$ (add $n$ boxes, remove 1) and $B_R$ (remove 1 box, add $n$), the Hilbert--Schmidt inner product is $\langle C, D \rangle_{\mathrm{HS}} = \sum_{\lambda, \mu} (d_\lambda d_\mu)^{-1} \mathrm{Tr}((c^{\lambda,\mu})^\top d^{\lambda,\mu})$.

Let $U^{(\lambda)}_{Q, T}$ be the $m_\lambda \times m_\lambda$ orthogonal intertwiner between the $S_n$-actions on $B_L(\lambda)$ and $B_R(\lambda)$, both given by Young's orthogonal form (since $(0,0,-1)$ is the shifted diagram $(1,1,0)$). Then the performance operator $\Omega_{n,3}$ is zero on all off-diagonal blocks $\lambda \ne \mu$ and rank-one on each diagonal block $(\lambda, \lambda)$:
$$\omega^{\lambda, \lambda} = \frac{d_\lambda}{9} |u^{(\lambda)}\rangle\langle u^{(\lambda)}|, \qquad u^{(\lambda)}_{(T, Q)} = U^{(\lambda)}_{Q, T}.$$
Any $Y \in \mathcal{L}_{\mathrm{comb}}^\perp$ (meaning $P_{\mathcal{L}_{\mathrm{comb}}}(Y) = 0$ under the exact bottom-up/top-down Hilbert--Schmidt orthogonal projection) satisfying $Y - \Omega_{n,3} \succeq 0$ gives the rigorous dual upper bound
$$\langle C, \Omega_{n,3} \rangle_{\mathrm{HS}} \le \langle C, Y \rangle_{\mathrm{HS}} = \langle C_{\mathrm{depol}}, Y \rangle_{\mathrm{HS}} = \frac{1}{3^{n+1}} \mathrm{Tr}(Y).$$
All intertwiner equations $S_R U^{(\lambda)} = U^{(\lambda)} S_L$, orthogonality $(U^{(\lambda)})^\top U^{(\lambda)} = I$, exact primal feasibility, exact dual orthogonality $P_{\mathcal{L}_{\mathrm{comb}}}(Y) = 0$, and exact $\mathrm{LDL}^\top$ positivity of $Y - \Omega_{n,3}$ over $K = \mathbb{Q}(\sqrt{2}, \sqrt{3}, \sqrt{5})$ are verified with zero floating-point operations in `verify_certificate.py`.

In particular, for $n = 2$, the exact $\mathbb{Q}(\sqrt{2})$ dual $9Y$ has blocks
$$9 y^{((1,0,0),(1,0,0))} = \begin{pmatrix} 4 & -2\sqrt{2} & 0 & 0 \\ -2\sqrt{2} & 4 & 0 & 0 \\ 0 & 0 & 4 & 2\sqrt{2} \\ 0 & 0 & 2\sqrt{2} & 2 \end{pmatrix}, \quad 9 y^{((1,0,0),(1,1,-1))} = \mathrm{diag}(3,2), \quad 9 y^{((1,0,0),(2,0,-1))} = \mathrm{diag}(0,3),$$
$$9 y^{((1,1,-1),(1,0,0))} = \begin{pmatrix} 8 & -4\sqrt{2} \\ -4\sqrt{2} & 8 \end{pmatrix}, \quad 9 y^{((1,1,-1),(1,1,-1))} = [6], \quad 9 y^{((1,1,-1),(2,0,-1))} = [0],$$
$$9 y^{((2,0,-1),(1,0,0))} = \begin{pmatrix} 20 & 10\sqrt{2} \\ 10\sqrt{2} & 10 \end{pmatrix}, \quad 9 y^{((2,0,-1),(1,1,-1))} = [10], \quad 9 y^{((2,0,-1),(2,0,-1))} = [15],$$
whose trace is $\mathrm{Tr}(9Y) = 99$, yielding $\mathrm{Tr}(Y)/27 = \frac{11}{27}$, matching the exact primal comb value $\frac{11}{27}$. $\square$

---

## 4. Theorem 3: Known Parallel Transposition Spectral Formula and Evaluation for $n = 6$

### Statement (Theorem 3, consequence of [4, 5, 6])
The following spectral formula and its value at $n=6$ are consequences of known results, not a new theorem. For deterministic **parallel** $n$-call protocols (applying $U^{\otimes n}$ in one round between a known pre-channel and post-channel), the optimal average process fidelity for transposing $U \in \mathrm{SU}(3)$ is
$$F^*_{\mathrm{par}}(n, 3) = \frac{1}{9}\lambda_{\max}(M_n^\top M_n),$$
where $M_n$ is the $0$--$1$ branching incidence matrix between $\mathrm{U}(3)$ irreps $\nu \in B_L^{(n)}$ of $(\mathbb{C}^3)^{\otimes n}$ and $\lambda \in B_L^{(n+1)}$ of $(\mathbb{C}^3)^{\otimes n} \otimes (\mathbb{C}^3)^*$ ($M_{n,\lambda,\nu} = 1$ iff $\lambda$ is obtained from $\nu$ by removing one box). In particular:
1. For $n = 6$ parallel calls, $\det(x I_7 - M_6^\top M_6) = (x - 2)(x - 1)^2 (x^2 - 8x + 13)(x^2 - 4x + 1)$, so
   $$F^*_{\mathrm{par}}(6, 3) = \frac{4 + \sqrt{3}}{9} < \frac{64}{100} < 1.$$
2. For every finite $n \ge 1$, $F^*_{\mathrm{par}}(n, 3) < 1$.

### Derivation from known results
By Quintino and Ebler [4, Theorem 3], the optimal average fidelity for parallel unitary transposition equals the optimal average fidelity for estimating $U\in\mathrm{SU}(3)$. By Yoshida et al. [5, Theorem 1 and Eqs. (6)--(10)], this common value also equals the optimal fidelity of deterministic port-based teleportation with $n+1$ ports, and
$$F_{\mathrm{est}}(n,d)=\vec v^{\,\top}M_{\mathrm{est}}(n,d)\,\vec v,\qquad M_{\mathrm{est}}(n,d)=\frac{1}{d^2}R(n,d)R(n,d)^\top,$$
where $R(n,d)$ is the $0$--$1$ matrix connecting Young diagrams by adding one box [5, Appendix D]. Mozrzymas et al. [6, Definitions 3 and 10, Theorems 23 and 30] introduced the corresponding teleportation matrix, indexed by Young diagrams, and showed that the optimal deterministic port-based teleportation fidelity is its largest eigenvalue divided by $d^2$.

The matrix $M_n$ above removes a box instead. Nevertheless, for every $n\ge 1$,
$$M_n^\top M_n=R(n,3)R(n,3)^\top.$$
To see this, let $\nu_1\ge\nu_2\ge\nu_3\ge 0$ be a partition of $n$. A box can be removed from row 1, 2, or 3 under the respective conditions $\nu_1>\nu_2$, $\nu_2>\nu_3$, or no condition (negative entries being allowed for $\mathrm{U}(3)$). A box can be added to row 1, 2, or 3 under the respective conditions: no condition, $\nu_1>\nu_2$, or $\nu_2>\nu_3$. Thus the diagonal entries agree. Distinct partitions $\nu,\nu'$ can share a neighbour only if $\nu'=\nu-e_i+e_j$ with $i\ne j$. In each of the six cases below, both candidate common neighbours are valid whenever $\nu$ and $\nu'$ are valid:

| $(i,j)$ | Condition from validity of $\nu'$ | $\nu-e_i$ | $\nu+e_j$ |
|---|---|---|---|
| $(1,2)$ | $\nu_1\ge\nu_2+2$ | valid | valid |
| $(2,1)$ | $\nu_2\ge\nu_3+1$ | valid | valid |
| $(2,3)$ | $\nu_2\ge\nu_3+2$ | valid | valid |
| $(3,2)$ | $\nu_1\ge\nu_2+1$ | valid | valid |
| $(1,3)$ | $\nu_1\ge\nu_2+1,\ \nu_2\ge\nu_3+1$ | valid | valid |
| $(3,1)$ | none | valid | valid |

Only one pair $(i,j)$ can connect a given pair $\nu,\nu'$, so the off-diagonal entries also agree. The largest eigenvalue is attained on a nonnegative unit vector because the matrix is nonnegative. Taking $d=3$ gives the formula. Evaluating the known matrix at $n=6$ gives $(4+\sqrt{3})/9$. Strict inequality for every finite $n$ also follows from [4, Theorem 4], which bounds the parallel fidelity by $1-1/(n+3)^2$. The contribution recorded here is this exact evaluation and its arithmetic certificate.

### Restatement in the present conventions
By diagonal $S_n$-invariance (simultaneously permuting $I_1, \dots, I_n$ and $O_1, \dots, O_n$) and multiplicity-freeness of the branching $\nu \to \lambda$ ($\mathrm{U}(3)$ box removal), the optimal parallel comb reduces on each $\lambda$ to a rank-one matrix $A^{\lambda, \lambda}_{\nu, \nu'} = \sqrt{x_\nu x_{\nu'}}\, d_\lambda$ with $p_\nu := m_\nu x_\nu \ge 0$, $\sum_\nu p_\nu = 1$, giving
$$F^*_{\mathrm{par}}(n, 3) = \frac{1}{9} \max_{\|\sqrt{p}\|_2 = 1} \sum_\lambda \Big(\sum_{\nu \to \lambda} \sqrt{p_\nu}\Big)^2 = \frac{1}{9}\lambda_{\max}(M_n^\top M_n).$$
Every row and column of $M_n$ has at most $3$ ones (at most $3$ rows of a $\mathrm{U}(3)$ diagram can add/remove a box), so $\|M_n\|_1 \le 3$ and $\|M_n\|_\infty \le 3$, hence $\lambda_{\max}(M_n^\top M_n) \le 9$. Since $M_n^\top M_n$ is irreducible (connected branching graph on partitions of $n$ with $\le 3$ parts) and the boundary irrep $\nu = (n, 0, 0)$ has column sum $2 < 3$ (only $(n-1, 0, 0)$ and $(n, 0, -1)$ are reachable), the Perron--Frobenius eigenvector $v \succ 0$ strictly obeys $(M_n^\top M_n v)_{(n,0,0)} < 9 v_{(n,0,0)}$ at the boundary or propagates strict inequality across the connected graph, so $\lambda_{\max}(M_n^\top M_n) < 9$ for every finite $n \ge 1$. For $n = 6$, the exact integer characteristic polynomial and explicit positive rational Collatz--Wielandt vector $v = (1000, 4732, 2732, 3732, 5464, 3732, 1000)^\top$ certify $\frac{1433}{250} \le \lambda_{\max}(M_6^\top M_6) = 4 + \sqrt{3} \le \frac{3915}{683} < \frac{576}{100}$, hence $F^*_{\mathrm{par}}(6, 3) < \frac{64}{100} < 1$. $\square$

---

## 5. Theorem-to-Check Mapping (`verify_certificate.py`)

| Theorem / Control | Checks in `verify_certificate.py` | Exact Arithmetic |
|---|---|---|
| AST float audit | `verify_no_floats` (1 check) | AST scan, zero float literals/refs |
| Theorem 1 ($a_2 \ge 2/3$) | `verify_theorem_1` (9 checks, incl. 1 negative control) | Exact `Fraction` |
| Theorem 2 ($n=1, 2, 3$ sequential) | `verify_theorem_2` (65 checks, incl. 3 negative controls) | Exact $K = \mathbb{Q}(\sqrt{2}, \sqrt{3}, \sqrt{5})$ + exact $\mathrm{LDL}^\top$ |
| Theorem 3 ($n=1..7$ parallel, $n=6$ exact) | `verify_theorem_3` (28 checks, incl. 1 negative control) | Exact `Fraction` determinant + Collatz--Wielandt |
| Revision 2 (preparation counterexample and parallel conventions) | `verify_revision_2` (12 checks, incl. 3 negative controls) | Exact `Fraction` |
| **Total** | **115 checks** | **Pure Python stdlib, fail-closed under `-O` (exit 2)** |

## 6. References
1. T. Odake, S. Yoshida, and M. Murao, *Analytical Lower Bound on Query Complexity for Transformations of Unknown Unitary Operations*, Phys. Rev. Lett. **135**, 230603 (2025); arXiv:2405.07625v4 (Eq. (A7) and Appendix B).
2. Y.-A. Chen, *A Catalytic Algorithm for Transposing Unknown Qutrit Unitaries with Tight Query Bounds*, arXiv:2610.12664v1, Theorem 1, Corollary 2, and Secs. S4--S5.
3. D. Grinko, S. Yoshida, M. Murao, and M. Ozols, *Sequential quantum processes with group symmetries*, arXiv:2510.07100v3, Tables 1--2 and Appendix B.1.
4. M. T. Quintino and D. Ebler, *Deterministic transformations between unitary operations: Exponential advantage with adaptive quantum circuits and the power of indefinite causality*, arXiv:2109.08202v3, Theorems 3 and 4.
5. S. Yoshida, Y. Koizumi, M. Studziński, M. T. Quintino, and M. Murao, *One-to-One Correspondence between Deterministic Port-Based Teleportation and Unitary Estimation*, arXiv:2408.11902v3, Theorem 1, Eqs. (6)--(10), Sec. III, and Appendix D.
6. M. Mozrzymas, M. Studziński, S. Strelchuk, and M. Horodecki, *Optimal Port-based Teleportation*, arXiv:1707.08456v1, Definitions 3 and 10, Theorems 23 and 30.
7. H.-M. Yu, Physics Commons [#11824](https://github.com/OpenRSI-Foundation/physics-commons/issues/11824), *Six forward calls cannot transpose an unknown qutrit gate; the exact minimum is seven*, [proof at commit fd63e46](https://github.com/hmyuuu/OP/blob/fd63e460d989f9f30e0badf19a83207c111edf24/problems/pc-091231-qutrit-gate-transpose-calls/proof.md), Theorems 1--3.
