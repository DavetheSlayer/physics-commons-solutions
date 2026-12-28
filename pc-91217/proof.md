# PC-91217: How Much Phase Information Can One Noiseless Ancilla Preserve Under Bit-Flip Noise?

## 1. Problem Setup and Notation

A sensing qubit $S$ and $n_A$ noiseless ancilla qubits $A$ form a $d$-dimensional system with $d = 2m$, $m = 2^{n_A}$ (for the target problem PC-91217, $n_A = 1$, $m = 2$, $d = 4$). By a fixed parameter-independent Pauli relabeling $(X, Y, Z) \mapsto (Z, X, Y)$ on $S$ (absorbing the basis change into the input state and the interleaved unitaries), one channel call acts on $S \otimes A$ as
$$
\mathcal{E}_\theta \otimes \mathrm{id}_A(\rho) = e^{-i\theta Y_S / 2}\,\mathcal{D}_\eta(\rho)\,e^{i\theta Y_S / 2},
$$
where $Y_S = Y \otimes I_A$, $Z_S = Z \otimes I_A$, $p = 1/10$, $\eta = 1 - 2p = 4/5$, and
$$
\mathcal{D}_\eta(\rho) = (1 - p)\rho + p Z_S \rho Z_S = P(\rho) + \eta Q(\rho).
$$
Here $P$ projects $d \times d$ matrices onto the $Z_S$-commuting block-diagonal subspace (two $m \times m$ diagonal blocks), and $Q = I - P$ projects onto the $Z_S$-anticommuting off-diagonal subspace.

A protocol prepares an arbitrary parameter-independent input state $\rho_{\mathrm{in}}$ on $S \otimes A$, applies $N$ calls to $\mathcal{E}_\theta \otimes \mathrm{id}_A$ interleaved with arbitrary parameter-independent unitaries $U_1, \dots, U_{N-1} \in \mathrm{U}(d)$ (with $U_N := I_d$), and outputs $\rho_\theta$. Writing $\rho_0 = \sum_j \lambda_j |j\rangle\langle j|$ and $\dot\rho = \partial_\theta \rho_\theta|_{\theta=0}$, the pointwise symmetric logarithmic derivative (SLD) quantum Fisher information is
$$
F_Q(\rho_\theta)\big|_{\theta=0} = \sum_{j,k:\,\lambda_j + \lambda_k > 0} \frac{2|\langle j|\dot\rho|k\rangle|^2}{\lambda_j + \lambda_k}.
$$
We seek the asymptotic linear coefficient
$$
c_1 = \limsup_{N\to\infty} \frac{1}{N} \sup_{\rho_{\mathrm{in}},\,\{U_j\}_{j=1}^{N-1}} F_Q(\rho_\theta)\big|_{\theta=0}
$$
for $n_A = 1$ ($d = 4$) and $p = 1/10$.

## 2. Main Results

We establish five theorems narrowing the certified interval for $c_1$ from $[10.33307446, 18]$ to $[10.67397112, 12.61872695]$ (a $74.6\%$ reduction in width):

1. **Theorem 1 (Exact Conditional-Variance Recurrence):** The error-string-averaged generator moments $A_k = \mathbb{E}[G_k]$ and $M_k = \mathbb{E}[G_k^2]$ satisfy an exact closed recurrence for the conditional variance $V_k := M_k - A_k^2 \succeq 0$:
   $$
   V_k = \mathcal{D}_\eta(U_k^\dagger V_{k+1} U_k) + (1 - \eta^2)(Y_S + B_{k,Q})^2, \qquad V_{N+1} = 0,
   $$
   where $B_k = U_k^\dagger A_{k+1} U_k = B_{k,P} + B_{k,Q}$, and $F_Q(\rho_\theta)|_{\theta=0} \le \lambda_{\max}(V_1) + \frac{1}{2}\mathrm{Tr}(A_1^2)$.
2. **Theorem 2 (Unconditional Sharp-Ancilla Upper Bound):** For every $N \ge 1$, $n_A \ge 0$ ($m = 2^{n_A}$), $p \in (0, 1/2)$ ($\eta = 1 - 2p$), arbitrary input state, arbitrary complex time-dependent unitaries $U_k \in \mathrm{U}(2m)$, and possibly rank-deficient output:
   $$
   F_Q(\rho_\theta)\big|_{\theta=0} \le \frac{(1 + \eta\sqrt{m})^2}{1 - \eta^2}\, N.
   $$
   At $n_A = 0$ ($m = 1$) this recovers the exact ancilla-free optimum $(1-p)/p = 9$. At $n_A = 1$ ($m = 2$, $p = 1/10$) it proves
   $$
   c_1 \le \frac{57 + 40\sqrt{2}}{9} < 12.61872695.
   $$
3. **Theorem 3 (Improved Unconditional Lower Bound):** A 6-block diffusive protocol with rational bias $b_0 = 1/1000$ and final odd-parity readout certifies
   $$
   c_1 \ge 10.67397112,
   $$
   with an accompanying exact rational finite-$N$ witness at $N = 180$ achieving parity FI per call in $[10.33521599, 10.33521600)$.
4. **Theorem 4 (Exact 7-Dimensional Parity-Decoupled $b_0 \to 0^+$ Limit):** Within the 4-parameter parity-preserving diffusive family, the $b_0 \to 0^+$ parity FI equals $2 q''(0)$ and decouples exactly into a 7-dimensional linear ODE, certifying $2 q''(0) \in [10.67411325, 10.67411326)$ for the 6-block protocol.
5. **Theorem 5 (Exact Conditional Reduction Theorem):** Isolates the two precise obstructions separating $10.67397112$ from $\frac{57 + 40\sqrt{2}}{9} \approx 12.61872694$.

---

## 3. Proof of Theorem 1 (Exact Conditional-Variance Recurrence)

**Step 1 (Convexity of pointwise SLD QFI without rank assumptions).**
Write the output state as a mixture over independent classical bit-flip strings $e = (e_1, \dots, e_N) \in \{0, 1\}^N$ with parameter-independent probabilities $p_e = \prod_{k=1}^N p^{e_k}(1-p)^{1-e_k}$:
$$
\rho_\theta = \sum_e p_e\,\rho_{e,\theta}, \qquad \rho_{e,\theta} = V_1(e;\theta)\,\rho_{\mathrm{in}}\,V_1(e;\theta)^\dagger,
$$
where $V_k(e;\theta)$ is the suffix unitary starting just before call $k$, satisfying $V_{N+1} = I_d$ and
$$
V_k(e;\theta) = V_{k+1}(e;\theta)\,U_k\,e^{-i\theta Y_S / 2}\,Z_S^{e_k}
$$
with $U_N = I_d$.

For any state $\rho_0 = \sum_j \lambda_j |j\rangle\langle j|$ and tangent $\dot\rho$ satisfying $\langle j|\dot\rho|k\rangle = 0$ whenever $\lambda_j + \lambda_k = 0$, the variational characterization of the pointwise SLD QFI holds identically:
$$
F_Q(\rho_\theta)\big|_{\theta=0} = \sup_{L = L^\dagger} \left(2\mathrm{Tr}(\dot\rho L) - \mathrm{Tr}(\rho_0 L^2)\right).
$$
Indeed, in the eigenbasis of $\rho_0$, $2\mathrm{Tr}(\dot\rho L) - \mathrm{Tr}(\rho_0 L^2) = \sum_{j,k} \left(2\dot\rho_{jk} L_{kj} - \frac{\lambda_j + \lambda_k}{2}|L_{jk}|^2\right)$. Whenever $\lambda_j + \lambda_k = 0$, both $\rho_0 |j\rangle = 0$ and $\langle k|\rho_0 = 0$; since $p_e > 0$ and $\rho_{e,0} \succeq 0$, this forces $\rho_{e,0}|j\rangle = 0$ and $\langle k|\rho_{e,0} = 0$ for every $e$, hence $\langle j|\dot\rho_e|k\rangle = -\frac{i}{2}\langle j|[H_e, \rho_{e,0}]|k\rangle = 0$ and $\dot\rho_{jk} = 0$. Maximizing termwise over $L_{jk}$ for $\lambda_j + \lambda_k > 0$ yields $L_{jk} = 2\dot\rho_{jk}/(\lambda_j + \lambda_k)$ and the exact pointwise SLD formula.

Because $\sup_{L=L^\dagger}(2\mathrm{Tr}(\dot\rho L) - \mathrm{Tr}(\rho_0 L^2))$ is a supremum of affine functions of $(\rho_0, \dot\rho)$, it is jointly convex with zero rank assumptions. Applying convexity first over the spectral decomposition of $\rho_{\mathrm{in}}$ (so we may restrict to a pure input $|\psi\rangle\langle\psi|$) and then over $e$ gives
$$
F_Q(\rho_\theta)\big|_{\theta=0} \le \mathbb{E}_e\left[F_Q(V_1(e;\theta)|\psi\rangle)\big|_{\theta=0}\right].
$$

**Step 2 (Generator recurrence).**
Define the Hermitian generator $G_k(e) := 2i\,V_k(e;0)^\dagger \dot V_k(e;0)$ (so $\dot V_k(e;0) = -\frac{i}{2} V_k(e;0) G_k(e)$ and $G_{N+1} = 0$). Differentiating $V_k(e;\theta) = V_{k+1}(e;\theta) U_k e^{-i\theta Y_S/2} Z_S^{e_k}$ at $\theta = 0$ yields
$$
G_k = Z_S^{e_k}\left(Y_S + U_k^\dagger G_{k+1} U_k\right) Z_S^{e_k}, \qquad G_{N+1} = 0.
$$
Each $G_k$ is Hermitian and traceless (since $\mathrm{Tr}(Y_S) = 0$ and unitary conjugation preserves trace). For a pure state $|\psi\rangle$, the unitary branch $V_1(e;\theta)|\psi\rangle$ has generator $G_1(e)/2$, so its SLD QFI is $4\,\mathrm{Var}_{|\psi\rangle}(G_1(e)/2) = \mathrm{Var}_{|\psi\rangle}(G_1(e))$. Therefore
$$
F_Q(\rho_\theta)\big|_{\theta=0} \le \mathbb{E}_e\left[\langle\psi|G_1(e)^2|\psi\rangle - \langle\psi|G_1(e)|\psi\rangle^2\right].
$$

**Step 3 (Exact recurrence for $V_k = M_k - A_k^2$).**
Define $A_k := \mathbb{E}[G_k]$, $M_k := \mathbb{E}[G_k^2]$, $V_k := M_k - A_k^2 = \mathbb{E}[(G_k - A_k)^2] \succeq 0$, and $B_k := U_k^\dagger A_{k+1} U_k$. Because $e_k$ is independent of $(e_{k+1}, \dots, e_N)$ and conjugation by $Z_S^{e_k}$ averaged over $e_k$ equals $\mathcal{D}_\eta$:
$$
A_k = \mathcal{D}_\eta(Y_S + B_k).
$$
Writing $Y_S + U_k^\dagger G_{k+1} U_k = (Y_S + B_k) + U_k^\dagger(G_{k+1} - A_{k+1})U_k$, the cross terms have zero expectation, so
$$
M_k = \mathcal{D}_\eta\left((Y_S + B_k)^2 + U_k^\dagger V_{k+1} U_k\right) = \mathcal{D}_\eta(U_k^\dagger V_{k+1} U_k) + \mathcal{D}_\eta\left((Y_S + B_k)^2\right).
$$
Subtracting $A_k^2 = (\mathcal{D}_\eta(Y_S + B_k))^2$ gives
$$
V_k = \mathcal{D}_\eta(U_k^\dagger V_{k+1} U_k) + \Delta_k, \qquad \Delta_k := \mathcal{D}_\eta(X_k^2) - (\mathcal{D}_\eta(X_k))^2, \quad X_k := Y_S + B_k.
$$
Decompose $X_k = X_{k,P} + X_{k,Q}$ into its $Z_S$-commuting ($P$) and $Z_S$-anticommuting ($Q$) parts. Since $X_{k,P}^2, X_{k,Q}^2 \in P$ and $\{X_{k,P}, X_{k,Q}\} \in Q$,
$$
\mathcal{D}_\eta(X_k^2) = X_{k,P}^2 + X_{k,Q}^2 + \eta\{X_{k,P}, X_{k,Q}\}, \qquad (\mathcal{D}_\eta(X_k))^2 = X_{k,P}^2 + \eta^2 X_{k,Q}^2 + \eta\{X_{k,P}, X_{k,Q}\}.
$$
The cross terms cancel identically, and since $Y_S \in Q$ we have $X_{k,Q} = Y_S + B_{k,Q}$. Hence
$$
\Delta_k = (1 - \eta^2)(Y_S + B_{k,Q})^2 \succeq 0.
$$

**Step 4 (Terminal bound).**
By Jensen's inequality, $\mathbb{E}_e[\langle\psi|G_1(e)|\psi\rangle^2] \ge \langle\psi|A_1|\psi\rangle^2$. Hence
$$
F_Q(\rho_\theta)\big|_{\theta=0} \le \langle\psi|M_1|\psi\rangle - \langle\psi|A_1|\psi\rangle^2 = \langle\psi|V_1|\psi\rangle + \mathrm{Var}_{|\psi\rangle}(A_1).
$$
For any traceless Hermitian matrix $A_1$ with extreme eigenvalues $\mu_{\max} \ge 0 \ge \mu_{\min}$, Popoviciu's inequality gives
$$
\mathrm{Var}_{|\psi\rangle}(A_1) \le \frac{1}{4}(\mu_{\max} - \mu_{\min})^2 \le \frac{1}{2}(\mu_{\max}^2 + \mu_{\min}^2) \le \frac{1}{2}\mathrm{Tr}(A_1^2).
$$
Therefore $F_Q(\rho_\theta)|_{\theta=0} \le \lambda_{\max}(V_1) + \frac{1}{2}\mathrm{Tr}(A_1^2)$, completing the proof of Theorem 1. $\square$

---

## 4. Proof of Theorem 2 (Unconditional Sharp-Ancilla Upper Bound)

For any real parameter $u > 1$, define the Lyapunov potential
$$
\Phi_k(u) := \lambda_{\max}(V_k) + \frac{u}{2}\,\mathrm{Tr}(A_k^2), \qquad k = 1, \dots, N + 1,
$$
with $\Phi_{N+1}(u) = 0$.

**Step 1 (Stepwise increment bound).**
Since $\mathcal{D}_\eta \circ \mathrm{Ad}_{U_k^\dagger}$ is a unital completely positive map, $\lambda_{\max}(\mathcal{D}_\eta(U_k^\dagger V_{k+1} U_k)) \le \lambda_{\max}(V_{k+1})$. By Weyl's inequality and Theorem 1,
$$
\lambda_{\max}(V_k) - \lambda_{\max}(V_{k+1}) \le \lambda_{\max}(\Delta_k) = (1 - \eta^2)\,\|Y_S + B_{k,Q}\|_{\mathrm{op}}^2.
$$
For the trace term, unitary invariance and Hilbert-Schmidt orthogonality of $P$ and $Q$ give
$$
\mathrm{Tr}(A_{k+1}^2) = \mathrm{Tr}(B_k^2) = \mathrm{Tr}(B_{k,P}^2) + \mathrm{Tr}(B_{k,Q}^2),
$$
$$
\mathrm{Tr}(A_k^2) = \mathrm{Tr}\big((B_{k,P} + \eta(Y_S + B_{k,Q}))^2\big) = \mathrm{Tr}(B_{k,P}^2) + \eta^2\,\mathrm{Tr}\big((Y_S + B_{k,Q})^2\big).
$$
The $P$-subspace term $\mathrm{Tr}(B_{k,P}^2)$ cancels identically:
$$
\mathrm{Tr}(A_k^2) - \mathrm{Tr}(A_{k+1}^2) = \eta^2\,\mathrm{Tr}\big((Y_S + B_{k,Q})^2\big) - \mathrm{Tr}(B_{k,Q}^2).
$$

**Step 2 (Singular-value reduction on the $m \times m$ off-diagonal block).**
Every Hermitian matrix in $Q$ has the $2 \times 2$ block form $\begin{pmatrix} 0 & C^\dagger \\ C & 0 \end{pmatrix}$ with $C \in \mathbb{C}^{m \times m}$. Since $Y_S = \begin{pmatrix} 0 & -i I_m \\ i I_m & 0 \end{pmatrix}$, write $B_{k,Q} = \begin{pmatrix} 0 & -i T^\dagger \\ i T & 0 \end{pmatrix}$ with $T \in \mathbb{C}^{m \times m}$. Then $Y_S + B_{k,Q} = \begin{pmatrix} 0 & -i(I_m + T)^\dagger \\ i(I_m + T) & 0 \end{pmatrix}$, so:
- $\|Y_S + B_{k,Q}\|_{\mathrm{op}}^2 = \|I_m + T\|_{\mathrm{op}}^2 = \sigma_1^2$, where $\sigma_1 \ge \sigma_2 \ge \dots \ge \sigma_m \ge 0$ are the singular values of $I_m + T$;
- $\mathrm{Tr}((Y_S + B_{k,Q})^2) = 2\|I_m + T\|_F^2 = 2\sum_{j=1}^m \sigma_j^2$;
- $\mathrm{Tr}(B_{k,Q}^2) = 2\|T\|_F^2 = 2\|(I_m + T) - I_m\|_F^2 = 2\left(\sum_{j=1}^m \sigma_j^2 + m - 2\mathrm{Re}\,\mathrm{Tr}(I_m + T)\right)$.

By von Neumann's trace inequality, $\mathrm{Re}\,\mathrm{Tr}(I_m + T) \le \sum_{j=1}^m \sigma_j$, hence
$$
\|T\|_F^2 \ge \sum_{j=1}^m (\sigma_j - 1)^2.
$$
Combining these estimates yields, for every $u > 1$,
$$
\Phi_k(u) - \Phi_{k+1}(u) \le (1 - \eta^2)\sigma_1^2 + u\sum_{j=1}^m \left(\eta^2 \sigma_j^2 - (\sigma_j - 1)^2\right) = f_1(\sigma_1) + \sum_{j=2}^m f_2(\sigma_j),
$$
where
$$
f_1(s) := -(1 - \eta^2)(u - 1) s^2 + 2u s - u, \qquad f_2(s) := -u(1 - \eta^2) s^2 + 2u s - u.
$$

**Step 3 (Exact completion of squares and optimization over $u > 1$).**
Since $u > 1$ and $\eta \in (0, 1)$, both $f_1$ and $f_2$ are strictly concave quadratics with exact global maxima:
$$
\max_{s \in \mathbb{R}} f_1(s) = \frac{u(\eta^2 u + 1 - \eta^2)}{(1 - \eta^2)(u - 1)}, \qquad \max_{s \in \mathbb{R}} f_2(s) = \frac{u\eta^2}{1 - \eta^2}.
$$
Summing gives, for every $u > 1$,
$$
\Phi_k(u) - \Phi_{k+1}(u) \le f_m(u) := \frac{u\big(m\eta^2 u + 1 - m\eta^2\big)}{(1 - \eta^2)(u - 1)}.
$$
Telescoping from $k = 1$ to $N$ (with $\Phi_{N+1}(u) = 0$) and using $u/2 > 1/2$ together with Theorem 1 gives
$$
F_Q(\rho_\theta)\big|_{\theta=0} \le \lambda_{\max}(V_1) + \frac{1}{2}\mathrm{Tr}(A_1^2) \le \lambda_{\max}(V_1) + \frac{u}{2}\mathrm{Tr}(A_1^2) = \Phi_1(u) \le f_m(u)\,N.
$$
Setting $w = u - 1 > 0$,
$$
f_m(1 + w) = \frac{(w + 1)(m\eta^2 w + 1)}{(1 - \eta^2)w} = \frac{1 + m\eta^2 + m\eta^2 w + w^{-1}}{1 - \eta^2} \ge \frac{1 + m\eta^2 + 2\eta\sqrt{m}}{1 - \eta^2} = \frac{(1 + \eta\sqrt{m})^2}{1 - \eta^2},
$$
with equality at $w^* = (\eta\sqrt{m})^{-1} > 0$, i.e., $u^* = 1 + (\eta\sqrt{m})^{-1} > 1$.

**Specializations ($p = 1/10$, $\eta = 4/5$):**
- For $n_A = 0$ ($m = 1$): $u^* = 9/4$ gives $f_1(9/4) = \frac{(9/5)^2}{9/25} = 9$, recovering the sharp ancilla-free constant.
- For $n_A = 1$ ($m = 2$): $f_2(u) = \frac{u(32u - 7)}{9(u - 1)}$ attains its minimum at $u^* = 1 + \frac{5}{4\sqrt{2}}$, yielding
  $$
  c_1 \le \frac{(1 + \frac{4}{5}\sqrt{2})^2}{9/25} = \frac{57 + 40\sqrt{2}}{9} \in [12.61872694, 12.61872695).
  $$
- Pure-rational certificate: evaluating at $u_{\mathrm{rat}} = 1883883/1000000 > 1$ directly certifies $c_1 \le f_2(u_{\mathrm{rat}}) < 12.61872695$ in exact rational arithmetic. $\square$

---

## 5. Proof of Theorem 3 (Improved 6-Block Diffusive Lower Bound)

Let $N$ be divisible by $6$, set $h = N^{-1/2}$, and introduce the local parameter $u = \sqrt{N}\,\theta$. Using the computational basis $\{|00\rangle, |01\rangle, |10\rangle, |11\rangle\}$ (sensing qubit $S$ first), define $T_{ij} = |j\rangle\langle i| - |i\rangle\langle j|$, $J = T_{02} + T_{13} = -i Y_S$, and $P_j = |j\rangle\langle j|$. Prepare $|00\rangle\langle 00|$ and divide the $N$ calls into $6$ equal blocks of $N/6$ calls. In block $r \in \{1, \dots, 6\}$, with integer parameters $(v_r, w_r, y_r, z_r)$ from the table below and fixed rational bias $b_0 = 1/1000$, set
$$
B_r = \frac{v_r T_{12} + w_r T_{03}}{100}, \qquad D_r = \frac{i(y_r P_2 + z_r P_3)}{10}, \qquad K(u) = \left(b_0 + \frac{u}{2}\right) J, \qquad A_r(u) = B_r + K(u),
$$
and apply the parameter-independent control unitary $U_r = e^{h^2 D_r} e^{h B_r} e^{h b_0 J}$ after each call in block $r$.

| Block $r$ | $v_r$ | $w_r$ | $y_r$ | $z_r$ |
|---:|---:|---:|---:|---:|
| 1 | $-75$ | $-11$ | $8$ | $10$ |
| 2 | $-32$ | $-17$ | $15$ | $3$ |
| 3 | $-13$ | $-23$ | $-61$ | $66$ |
| 4 | $0$ | $-32$ | $-52$ | $57$ |
| 5 | $14$ | $-40$ | $-72$ | $51$ |
| 6 | $50$ | $-69$ | $-150$ | $150$ |

**Diffusive-limit convergence of state and tangent.**
Write $L_M(X) := [M, X]$. Combining the query rotation $e^{h(u/2)J}$ with $U_r$ via Baker-Campbell-Hausdorff gives
$$
U_r e^{h(u/2)J} = \exp\Big(h A_r(u) + h^2\big(D_r + \tfrac{1}{2}[B_r, K(u)]\big) + O(h^3)\Big).
$$
Acting on the augmented 16-dimensional real space of pairs $(\rho, \partial_u \rho)|_{u=0}$ (where each linear superoperator $\mathcal{T}(u)$ acts as the block lower-triangular matrix $\begin{pmatrix}\mathcal{T} & 0 \\ \mathcal{T}' & \mathcal{T}\end{pmatrix}$), the noise map $\mathcal{D}_\eta = P + \eta Q$ has $P$-eigenvalue $1$ and $Q$-eigenvalue $\eta = 4/5 < 1$. Writing $x_j = P\rho_j$ and $b_j = Q\rho_j$ (in the augmented space), since $L_{A_r}$ exchanges $P$ and $Q$ while $L_{D_r + [B_r, K]/2}$ and $L_{A_r}^2$ preserve $P$ and $Q$, each step satisfies
$$
x_{j+1} = x_j + h\eta L_{A_r} b_j + h^2\big(L_{D_r + [B_r, K]/2} + \tfrac{1}{2} L_{A_r}^2\big) x_j + O(h^3),
$$
$$
b_{j+1} = \eta b_j + h L_{A_r} x_j + O(h^2).
$$
For sufficiently small $h$, the diagonal block norms are $\le 1 + C h^2$ on $P$ and $\le \eta + C h^2 < 1$ on $Q$, with $O(h)$ off-diagonal coupling. Starting from $b_0^{\mathrm{fast}} = 0$, geometric summation bounds $\|b_j\| \le C' h \max_{s \le j}\|x_s\|$, so $\max_{s \le N}\|x_s\|$ stays uniformly bounded over $N = h^{-2}$ steps and $x_{j+1} - x_j = O(h^2)$. Within each block (counting $j$ from the block start), subtracting $h L_{A_r} x_j / (1 - \eta)$ from the fast recurrence gives
$$
b_j = \frac{h}{1 - \eta} L_{A_r} x_j + O(h^2) + O(h \eta^j).
$$
Substituting into the slow recurrence yields an Euler step of size $h^2 = 1/N$ with augmented generator on $P$:
$$
\mathcal{L}_r(u) = L_{D_r + [B_r, K(u)]/2} + \left(\frac{1}{2} + \frac{\eta}{1 - \eta}\right) L_{A_r(u)}^2 = L_{D_r + [B_r, K(u)]/2} + \frac{9}{2} L_{A_r(u)}^2.
$$
The per-step errors $O(h^3 + h^2\eta^j)$ sum to $O(h)$ across all $6$ blocks and $N = h^{-2}$ steps. Hence the limiting augmented state $(\rho_\infty, \partial_u \rho_\infty)$ equals $\big(\prod_{r=6}^{1} e^{\mathcal{L}_r / 6}\big)(P_0, 0)$.

**Exact rational Taylor certification.**
Measuring odd parity $P_1 + P_2$ gives classical Bernoulli Fisher information per call $F_{\mathrm{parity}}(N)/N = (\partial_u q_N)^2 / [q_N(1 - q_N)] \to (\partial_u q_\infty)^2 / [q_\infty(1 - q_\infty)]$ as $N \to \infty$, since $0 < q_\infty < 1/2$ and $\partial_u q_\infty > 0$, and $F_Q(\rho_\theta) \ge F_{\mathrm{parity}}$ for every POVM. In `verify_certificate.py`, each $\frac{1}{6}\mathcal{L}_r$ is represented as an exact $16 \times 16$ integer matrix over common denominator $\mathrm{DEN}_6 = 12{,}000{,}000$. Truncating each exponential at Taylor order $190$ gives total induced $\ell_\infty$-norm sum $b_* = 59{,}399{,}491 / 3{,}000{,}000 < 20$. By the multinomial theorem, every omitted product term has total degree $\ge 191$, so the coordinatewise error is bounded by
$$
\mathrm{tail} = \frac{b_*^{191}}{191!\,(1 - b_*/192)} < 10^{-25}.
$$
Adding $2\,\mathrm{tail}$ to each of $q_\infty$ and $\partial_u q_\infty$ certifies $q_\infty \in [0.0000106740, 0.0000106741)$, $\partial_u q_\infty \in [0.01067394, 0.01067395)$, and
$$
\frac{(\partial_u q_\infty)^2}{q_\infty(1 - q_\infty)} \in [10.67397112, 10.67397113),
$$
proving $c_1 \ge 10.67397112$. Furthermore, `verify_certificate.py` propagates an exact rational finite-$N$ witness at $N = 180$ ($6$ blocks of $30$ calls using rational Weierstrass gates) and certifies its exact rational parity FI per call in $[10.33521599, 10.33521600)$. $\square$

---

## 6. Proof of Theorem 4 (Exact 7-Dimensional Parity-Decoupled $b_0 \to 0^+$ Limit)

Set $b_0 = 0$ in the 4-parameter family $B = v T_{12} + w T_{03}$, $D = i(y P_2 + z P_3)$, $K(u) = (u/2)J$. Then the diffusive generator on the 8-dimensional slow space $P$ is an exact quadratic polynomial in $u$:
$$
\mathcal{L}(u) = \mathcal{L}_0 + u\mathcal{L}_1 + u^2\mathcal{L}_2,
$$
where $\mathcal{L}_0 = L_D + \frac{9}{2}L_B^2$, $\mathcal{L}_1 = L_{[B,J]/4} + \frac{9}{4}(L_B L_J + L_J L_B)$, and $\mathcal{L}_2 = \frac{9}{8}L_J^2$. Decompose $P$ into:
- Even-parity populations $P_{\mathrm{even}} = \mathrm{span}\{P_0, P_3\}$ (2 dims),
- Odd-parity populations $P_{\mathrm{odd}} = \mathrm{span}\{P_1, P_2\}$ (2 dims),
- Parity-changing coherences $P_{\mathrm{coh}} = \mathrm{span}\{\mathrm{Re}\,|00\rangle\langle 01|, \mathrm{Im}\,|00\rangle\langle 01|, \mathrm{Re}\,|10\rangle\langle 11|, \mathrm{Im}\,|10\rangle\langle 11|\}$ (4 dims).

Because $B$ and $D$ preserve parity while $J$ flips parity:
- $\mathcal{L}_0$ preserves $P_{\mathrm{even}}$, $P_{\mathrm{odd}}$, and $P_{\mathrm{coh}}$ separately, and conserves total odd population $\mathrm{Tr}((P_1 + P_2)\mathcal{L}_0(X)) = 0$ for all $X \in P_{\mathrm{odd}}$;
- $\mathcal{L}_1$ maps $P_{\mathrm{even}} \to P_{\mathrm{coh}}$ and $P_{\mathrm{coh}} \to P_{\mathrm{even}} \oplus P_{\mathrm{odd}}$;
- $\mathcal{L}_2$ maps $P_{\mathrm{even}} \to P_{\mathrm{even}} \oplus P_{\mathrm{odd}}$.

Starting from $P_0 \in P_{\mathrm{even}}$, the Taylor coefficients $(\rho^{(0)}, \rho^{(1)}, \frac{1}{2}\rho^{(2)})$ at $u = 0$ satisfy $\rho^{(0)} \in P_{\mathrm{even}}$, $\rho^{(1)} \in P_{\mathrm{coh}}$, and the odd-parity probability satisfies $q(0) = 0$, $q'(0) = 0$, with $\frac{1}{2}q''(0) = \mathrm{Tr}((P_1 + P_2)\cdot \frac{1}{2}\rho^{(2)})$ evolving inside a closed 7-dimensional linear ODE on $(p_0, p_3, \mathrm{Re}\,c_{01}, \mathrm{Im}\,c_{01}, \mathrm{Re}\,c_{23}, \mathrm{Im}\,c_{23}, \frac{1}{2}q'')$. Shifting $u \to u + 2 b_0$ (which is algebraically equivalent to restoring bias $b_0 J$) and taking $b_0 \to 0^+$ yields by L'Hôpital's rule:
$$
\lim_{b_0 \to 0^+} \frac{(q'(2 b_0))^2}{q(2 b_0)(1 - q(2 b_0))} = \lim_{\epsilon \to 0^+} \frac{(q''(0)\epsilon)^2}{\frac{1}{2}q''(0)\epsilon^2} = 2 q''(0).
$$
In `verify_certificate.py`, all zero-leakage block conditions are verified identically in exact integer arithmetic, and exact Taylor summation at order $160$ (tail $< 10^{-25}$) certifies $2 q''(0) \in [10.67411325, 10.67411326)$ for the 6-block protocol. $\square$

---

## 7. Theorem 5 (Exact Conditional Reduction Theorem for the Remaining Gap)

The remaining gap $c_1 \in [10.67397112, 12.61872695]$ reduces cleanly to two explicit open questions:

1. **Anisotropy-dissipation coupling in the conditional-variance recurrence:** In Theorem 2, the only slack between $\lambda_{\max}(V_1)$ and the stepwise Lyapunov bound $\frac{57+40\sqrt{2}}{9}N$ comes from replacing $\lambda_{\max}(\mathcal{D}_\eta(U_k^\dagger V_{k+1} U_k) + \Delta_k)$ by $\lambda_{\max}(V_{k+1}) + \lambda_{\max}(\Delta_k)$. Saturating the bound requires $\sigma_1(I_2 + T) \approx 5.92$ and $\sigma_2(I_2 + T) = 25/9 \approx 2.78$ at every step, which requires rotating $A_{k+1,P}$ into $Q$ via $U_k$. Any such rotation simultaneously mixes the eigenspaces of $V_{k+1}$ under $\mathcal{D}_\eta \circ \mathrm{Ad}_{U_k^\dagger}$, contracting the anisotropy $\lambda_{\max}(V_k) - \frac{1}{4}\mathrm{Tr}(V_k)$ toward zero (whereas $\frac{1}{4}\mathrm{Tr}(V_1) \le 9N$). Quantifying this joint contraction in a matrix or spectral Lyapunov functional is the exact converse obstruction to lowering the upper bound below $\frac{57+40\sqrt{2}}{9}$.
2. **Optimality of the diffusive class and block-count limit:** In the diffusive limit, $(m(t), a(t)) = \lim_{N\to\infty}(M_{\lfloor(1-t)N\rfloor}/N, A_{\lfloor(1-t)N\rfloor}/\sqrt{N})$ obeys
   $$
   \frac{da}{dt} = \mathcal{L}^\dagger(a) - 4[B, Y_S], \qquad \frac{dm}{dt} = \mathcal{L}^\dagger(m) + 9 I_4 - 9\{Y_S, [B, a]\} - 4\{a, [B, Y_S]\},
   $$
   with $a(0) = m(0) = 0$ and $m(t) - a(t)^2 = 9\int_0^t \Phi_{s\to t}^\dagger((Y_S - [B(s), a(s)])^2)\,ds$. Numerical exploration shows that 12-block parity-preserving diffusive protocols reach $2q''(0) \approx 10.7259$, and 3-block unconstrained diffusive protocols reach $\langle 00|m(1)|00\rangle \approx 10.7980$. Determining both the supremum of this continuous-time optimal-control problem over measurable $(B(t), D(t))$ and whether strong $O(1)$ unitaries can ever exceed it remains open.
