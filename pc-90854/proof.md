# Rigorous Partial Progress on PC-90854: Two-Dimensional Electron Gas Low-Density Ferromagnetism

## 1. Exact Model, Notation, and Summary of Main Results

We work directly on the exact two-dimensional jellium Hamiltonian specified in Physics Commons problem **PC-90854** (Issue #7066), in Hartree atomic units ($\hbar = m_e = e = 1$).

Let $r_s > 0$, let $L \ge 2$ be an integer, and let $N = L^2$. Let $a_1, a_2 \in \mathbb{R}^2$ be two vectors of equal length $a := |a_1| = |a_2|$ enclosing an angle of $60^\circ$ such that $|a_1 \times a_2| = \pi r_s^2$. Equivalently,
$$
a = \left(\frac{2\pi}{\sqrt{3}}\right)^{1/2} r_s, \qquad |\mathbb{T}| = L^2 |a_1 \times a_2| = N \pi r_s^2,
$$
where $\mathbb{T} = \mathbb{T}_{L,r_s} := \mathbb{R}^2 / (L\Lambda)$ is the triangular torus with lattice $\Lambda := a_1 \mathbb{Z} + a_2 \mathbb{Z}$ and reciprocal lattice $\mathbb{T}^* = \{ q \in \mathbb{R}^2 : q \cdot (L a_k) \in 2\pi \mathbb{Z},\ k=1,2 \}$. The periodic neutralizing-background Coulomb kernel and $N$-electron Hamiltonian are
$$
v(x) = \frac{1}{|\mathbb{T}|} \sum_{q \in \mathbb{T}^* \setminus \{0\}} \frac{2\pi}{|q|} e^{i q \cdot x}, \qquad
H = H(L, r_s) = -\frac{1}{2} \sum_{i=1}^N \Delta_{x_i} + \sum_{1 \le i < j \le N} v(x_i - x_j),
$$
defined as the Friedrichs extension of its quadratic form on $H^1(\mathbb{T}^N)$ (the Coulomb singularity $v(x) - 1/|x| \in C^\infty$ near $0$ is infinitesimally form-bounded with respect to $-\Delta$ in two dimensions by the 2D Kato–Hardy inequality).

Let:
- $\mathcal{H}_F := \bigwedge^N (L^2(\mathbb{T}) \otimes \mathbb{C}^2)$ be the full spin-$1/2$ fermionic Hilbert space, and $E(L, r_s) := \inf \mathrm{spec}(H|_{\mathcal{H}_F})$;
- $\mathcal{H}_{\mathrm{pol}} := \bigwedge^N L^2(\mathbb{T})$ be the fully spin-polarized (spatial antisymmetric) subspace, and $E_{\mathrm{pol}}(L, r_s) := \inf \mathrm{spec}(H|_{\mathcal{H}_{\mathrm{pol}}})$;
- $\delta(r_s) := \limsup_{L \to \infty} \frac{E_{\mathrm{pol}}(L, r_s) - E(L, r_s)}{L^2} \ge 0$.

The open **Task** asks to prove or disprove the existence of $r_0 < \infty$ such that $\delta(r_s) = 0$ for all $r_s \ge r_0$. **Milestone 1** asks for $\delta(r_s) \le e^{-c\sqrt{r_s}}$ for $r_s \ge r_0$. **Milestone 2** asks, for a single $L \ge 8$ with no prime factor $p \equiv 1 \pmod 3$, to prove that the $N=L^2$ ground state has total spin $S = N/2$ for all sufficiently large $r_s$ (taking as hypothesis that $\Lambda$ is the unique classical minimizer up to translation).

We establish **five unconditional theorems** directly on $H(L, r_s)$ and **one Exact Conditional Reduction Theorem** isolating the exact tunneling gap to the Task and Milestones 1–2:

1. **Theorem 1 ($SU(2)$ Spin-Sector Decomposition, $r_s$-Scaling, Virial/Hellmann–Feynman Identities, and Zeeman Equivalence).** Exact Schur–Weyl spin-sector decomposition $E = \min_S E_S$, exact unitary dilation $U_{r_s} H(L,r_s) U_{r_s}^{-1} = r_s^{-2} \hat{T}_L + r_s^{-1} \hat{V}_L$, concavity of $r_s^2 E_S(L, r_s)$, strict monotonicity $\partial_{r_s}(r_s E_S) = -T_S/r_s < 0$, and the two-sided Zeeman magnetization criterion.
2. **Theorem 2 (3D-Harmonic Smearing Electrostatic Stability Bound & Disjoint-Disk Wigner-Crystal Upper Bound).** A completely self-contained 3D-harmonic smearing proof on $\mathbb{T} \times \mathbb{R}$ yielding the universal lower bound $E(L,r_s)/N \ge -\frac{6\sqrt{6}}{5\sqrt{7}} r_s^{-1} - \frac{1}{2} c_{\mathbb{T}}$ (within $0.44\%$ of the exact triangular-lattice Madelung constant $e_{\mathrm{tri}} \approx -1.106103$, with zero external theorems), exact finite-$L$ cancellation of $-\frac{1}{2}c_{\mathbb{T}}$ against $V_{\mathrm{tri}}(L,r_s)/N = e_{\mathrm{tri}}(1 - 1/L)/r_s$, and an explicit disjoint-disk Wigner-crystal trial-state upper bound $E_{\mathrm{pol}}(L,r_s)/N \le V_{\mathrm{tri}}(L,r_s)/N + C_{\mathrm{WC}} r_s^{-3/2}$ with explicit constant $C_{\mathrm{WC}} = \frac{17}{5}$ for all $r_s \ge 105$.
3. **Theorem 3 (Exact $N=2$ No-Ferromagnetism Theorem & Exact Plane-Wave Hartree–Fock Mean-Field No-Go).** Unconditional proof via Perron–Frobenius positivity-improving semigroups that for $N=2$ on $\mathbb{T}$, $E_{S=0}(2, r_s) < E_{S=1}(2, r_s)$ for **every** $r_s > 0$; plus exact computation of the 2D plane-wave Hartree–Fock transition $r_s^{\mathrm{HF}} = \frac{3\pi(2+\sqrt{2})}{16} \approx 2.01114$ and a rigorous proof that the $O(1/r_s)$ correlation deficit $|e_{\mathrm{tri}}| - \frac{8}{3\pi} \approx 0.25728$ strictly exceeds the entire Hartree–Fock polarization gain $\frac{8 - 4\sqrt{2}}{3\pi} \approx 0.24862$, so mean-field theory cannot decide low-density ferromagnetism.
4. **Theorem 4 (Exact Thouless–Roger Ring-Exchange Algebra & Multi-Ring Ferromagnetic Stability Theorem).** Exact spin-$1/2$ permutation identities $P_{ij} = \frac{1}{2} + 2\mathbf{S}_i \cdot \mathbf{S}_j$ and $2 - P_{ijk} - P_{ijk}^{-1} = (1-P_{ij})+(1-P_{jk})+(1-P_{ki})$, exact 2-cycle/3-cycle reduction to $(2J_3 - J_2)\sum_{\langle i,j\rangle}(1 - P_{ij})$, and a universal Cauchy–Schwarz $n$-cycle domination inequality $0 \le 2I - P_C - P_C^{-1} \le \frac{2(n-1)^2}{n} \sum_{e \in E(C)}(I - P_e)$ ($n \ge 3$), giving the explicit multi-ring ferromagnetic stability criterion $2J_3 > J_2 + 18 J_4 + \frac{50}{3} J_{6,\mathrm{hex}}$ on $\Lambda_L$ for all $L \ge 4$.
5. **Theorem 5 (Eisenstein-Integer Torus Commensurability Theorem & Row-Sliding Parity Obstruction).** Complete classification of rotated commensurate triangular lattices on $\mathbb{T}_L$ via $\mathbb{Z}[\omega]$: the exact multiplicity is $\mathcal{M}(L) = \prod_{p^e \| L,\, p \equiv 1 \pmod 3} (2e+1)$, so $\mathcal{M}(L) = 1$ if and only if $L$ has no prime factor $p \equiv 1 \pmod 3$ (explaining the Milestone 2 hypothesis); together with exact permutation-sign parity proofs that global lattice translation is always even ($+1$) whereas single-row sliding has sign $(-1)^{L-1}$ (antiferromagnetic for all even $L$).
6. **Theorem 6 (Exact Conditional Reduction Theorem).** Exact Löwdin / variational bridge from the microscopic Hamiltonian $H(L, r_s)$ to Milestone 1, Milestone 2, and the full Task $\delta(r_s) = 0$.

---

## 2. Theorem 1: $SU(2)$ Spin-Sector Structure, $r_s$-Scaling, Virial Identities, and Zeeman Equivalence

**Theorem 1.** *Fix any integer $L \ge 2$ ($N = L^2$) and $r_s > 0$.*
1. *(Spin-sector decomposition.)* *Let $\mathbf{S} = \sum_{i=1}^N \mathbf{S}_i$ be the total spin operator on $\mathcal{H}_F$, with $S^2$ eigenvalues $S(S+1)$ for $S \in \{S_{\min}, S_{\min}+1, \dots, N/2\}$ ($S_{\min} = 0$ if $L$ is even, $1/2$ if $L$ is odd). Each sector $\mathcal{H}_{F,S}$ is invariant under $H(L, r_s)$ and decomposes as $(2S+1)$ isomorphic copies of the spatial Schur–Weyl subspace $\mathcal{H}_{\lambda(S)} \subset L^2(\mathbb{T}^N)$ corresponding to the two-column Young diagram $\lambda(S) = (2^{N/2 - S}, 1^{2S})$. Setting $E_S(L, r_s) := \inf \mathrm{spec}(H|_{\mathcal{H}_{F,S}})$, we have*
   $$
   E(L, r_s) = \min_{S_{\min} \le S \le N/2} E_S(L, r_s), \qquad E_{\mathrm{pol}}(L, r_s) = E_{N/2}(L, r_s) \ge E(L, r_s).
   $$
2. *(Exact $r_s$-scaling.)* *Let $\mathbb{T}_1 := \mathbb{T}_{L, 1}$ be the unit-$r_s$ torus ($|\mathbb{T}_1| = N\pi$) and define the unitary dilation $(U_{r_s} \psi)(y_1, \dots, y_N) := r_s^{N} \psi(r_s y_1, \dots, r_s y_N)$ from $L^2(\mathbb{T}_{L,r_s}^N)$ onto $L^2(\mathbb{T}_1^N)$ (acting trivially on spin). Then*
   $$
   U_{r_s} H(L, r_s) U_{r_s}^{-1} = \frac{1}{r_s^2} \hat{T}_L + \frac{1}{r_s} \hat{V}_L,
   $$
   *where $\hat{T}_L = -\frac{1}{2}\sum_{i=1}^N \Delta_{y_i}$ and $\hat{V}_L = \sum_{1 \le i < j \le N} v_1(y_i - y_j)$ are independent of $r_s$.*
3. *(Concavity, Virial / Hellmann–Feynman identity, and strict monotonicity.)* *For every $S$, the function $f_S(r_s) := r_s^2 E_S(L, r_s)$ is concave on $(0, \infty)$ (hence continuous, locally Lipschitz, and differentiable a.e., with finite left and right derivatives everywhere). The same holds for $f(r_s) := r_s^2 E(L, r_s) = \min_S f_S(r_s)$. At every point of differentiability (and with $T_S, V_S$ evaluated in any ground state of $H|_{\mathcal{H}_{F,S}}$),*
   $$
   \frac{\partial E_S(L, r_s)}{\partial r_s} = -\frac{2 T_S(L, r_s) + V_S(L, r_s)}{r_s}, \qquad
   \frac{\partial (r_s E_S(L, r_s))}{\partial r_s} = -\frac{T_S(L, r_s)}{r_s} < 0.
   $$
   *In particular, $r_s E_S(L, r_s)$ is strictly decreasing on $(0, \infty)$ for every $S$ and every $L \ge 2$.*
4. *(Zeeman magnetization equivalence.)* *For $h > 0$, let $H_h := H - h S^z$ and let $\langle S^z \rangle_h$ be the expectation of $S^z$ in any ground state of $H_h$. Then*
   $$
   0 \le \frac{1}{2} - \frac{\langle S^z \rangle_h}{N} \le \frac{E_{\mathrm{pol}}(L, r_s) - E(L, r_s)}{h N}.
   $$
   *Consequently, if $\delta(r_s) = 0$, then $\lim_{L \to \infty} \langle S^z \rangle_h / N = \frac{1}{2}$ for every $h > 0$. Conversely, if $\delta(r_s) > 0$, then along any sequence $L_k \to \infty$ achieving $(E_{\mathrm{pol}}(L_k, r_s) - E(L_k, r_s))/L_k^2 \to \delta(r_s)$, no ground state of $H_h$ can have $\langle S^z \rangle_h = N/2$ for any $0 < h < 2\delta(r_s)$ and sufficiently large $k$.*

### Proof of Theorem 1

**(1)** The operator $H(L, r_s)$ acts purely on spatial coordinates and commutes with all particle permutations $P_\pi^{\mathrm{space}}$ ($\pi \in S_N$) and all spin operators $\mathbf{S} = \sum_{i=1}^N \mathbf{S}_i$. By Schur–Weyl duality on $(\mathbb{C}^2)^{\otimes N}$,
$$
(\mathbb{C}^2)^{\otimes N} \cong \bigoplus_{S = S_{\min}}^{N/2} W_S \otimes V_{\mu(S)},
$$
where $W_S$ is the $(2S+1)$-dimensional irreducible representation of $SU(2)$ and $V_{\mu(S)}$ is the irreducible representation of $S_N$ indexed by the two-row partition $\mu(S) = (N/2 + S, N/2 - S)$. Since $\mathcal{H}_F$ is the alternating (sign-representation) component of $L^2(\mathbb{T}^N) \otimes (\mathbb{C}^2)^{\otimes N}$ under the diagonal $S_N$-action, and $V_\lambda \otimes V_\mu$ contains the sign representation (with multiplicity $1$) if and only if $\lambda = \mu'$ (the conjugate partition), we obtain the orthogonal $H$-invariant decomposition
$$
\mathcal{H}_F \cong \bigoplus_{S = S_{\min}}^{N/2} W_S \otimes \mathcal{H}_{\lambda(S)}, \qquad \lambda(S) = \mu(S)' = (2^{N/2 - S}, 1^{2S}).
$$
For $S = N/2$, $\lambda(N/2) = (1^N)$ is the totally antisymmetric spatial sector $\mathcal{H}_{\mathrm{pol}} = \bigwedge^N L^2(\mathbb{T})$. Since $H$ acts as $\mathrm{Id}_{W_S} \otimes H|_{\mathcal{H}_{\lambda(S)}}$, the infimum of the spectrum over $\mathcal{H}_F$ is $\min_S E_S(L, r_s)$, and $E_{\mathrm{pol}} = E_{N/2} \ge E$.

**(2)** Under $x_i = r_s y_i$, $y_i \in \mathbb{T}_1$, the Jacobian is $r_s^{2N}$, so $(U_{r_s}\psi)(y) = r_s^N \psi(r_s y)$ is unitary from $L^2(\mathbb{T}_{L,r_s}^N)$ to $L^2(\mathbb{T}_1^N)$. The Laplacian scales as $\Delta_{x_i} = r_s^{-2} \Delta_{y_i}$. For the reciprocal lattice, $q \in \mathbb{T}_{L,r_s}^*$ corresponds to $k = r_s q \in \mathbb{T}_1^*$, while $|\mathbb{T}_{L,r_s}| = r_s^2 |\mathbb{T}_1|$, so
$$
v_{L,r_s}(r_s y) = \frac{1}{r_s^2 |\mathbb{T}_1|} \sum_{k \in \mathbb{T}_1^* \setminus \{0\}} \frac{2\pi}{|k|/r_s} e^{i k \cdot y} = \frac{1}{r_s} v_1(y).
$$
Thus $U_{r_s} H(L, r_s) U_{r_s}^{-1} = r_s^{-2} \hat{T}_L + r_s^{-1} \hat{V}_L$, which preserves every $SU(2)$ and $S_N$ symmetry sector.

**(3)** By part (2), for every $S$,
$$
f_S(r_s) = r_s^2 E_S(L, r_s) = \inf_{\substack{\psi \in \mathcal{H}_{F,S}(\mathbb{T}_1) \\ \|\psi\| = 1}} \left( \langle \psi, \hat{T}_L \psi \rangle + r_s \langle \psi, \hat{V}_L \psi \rangle \right).
$$
As a pointwise infimum of affine functions of $r_s$, $f_S(r_s)$ is concave on $(0, \infty)$, and $f(r_s) = \min_S f_S(r_s)$ is also concave. By the envelope theorem for concave functions (Hellmann–Feynman), at any point of differentiability $r_s$ with normalized ground state $\psi_{S,r_s}$ of $\hat{T}_L + r_s \hat{V}_L$ (which exists because $H(L,r_s)$ has compact resolvent on the compact torus $\mathbb{T}^N$),
$$
f_S'(r_s) = \langle \psi_{S,r_s}, \hat{V}_L \psi_{S,r_s} \rangle = r_s V_S(L, r_s).
$$
Since $f_S(r_s) = r_s^2 E_S = r_s^2 (T_S + V_S)$, we have $r_s^2 E_S' + 2 r_s E_S = r_s V_S$, giving
$$
E_S'(r_s) = -\frac{2 T_S + V_S}{r_s}, \qquad \frac{d}{dr_s}(r_s E_S) = E_S + r_s E_S' = -\frac{T_S(L, r_s)}{r_s}.
$$
We claim $T_S(L, r_s) > 0$ for every $N = L^2 \ge 4$ and every $S$. Indeed, $\langle \psi, \hat{T}_L \psi \rangle = \frac{1}{2} \sum_{i=1}^N \|\nabla_{y_i} \psi\|^2 = 0$ would force $\psi(y_1, \dots, y_N)$ to be spatially constant on $\mathbb{T}_1^N$, hence totally symmetric under $S_N$ (Young diagram $(N)$). Because $N \ge 4$ and every fermionic spatial Young diagram $\lambda(S) = (2^{N/2 - S}, 1^{2S})$ has at most $2$ columns, $(N)$ cannot occur in $\mathcal{H}_F$ (at most $2$ electrons can occupy the zero-momentum orbital $k=0$, one spin-$\uparrow$ and one spin-$\downarrow$). Thus $T_S(L, r_s) > 0$ everywhere, and because $r_s E_S(r_s) = f_S(r_s)/r_s$ is locally Lipschitz with a.e. derivative $-T_S/r_s < 0$, it is strictly decreasing on $(0, \infty)$.

**(4)** Since $[H, S^z] = 0$, the spectrum of $H_h$ on $\mathcal{H}_F$ satisfies $\inf \mathrm{spec}(H_h) \le E_{\mathrm{pol}} - h N/2$ (evaluating in a polarized $S^z = N/2$ ground state of $H|_{\mathcal{H}_{\mathrm{pol}}}$). For any ground state $\psi_h$ of $H_h$,
$$
E \le \langle \psi_h, H \psi_h \rangle = \inf \mathrm{spec}(H_h) + h \langle S^z \rangle_h \le E_{\mathrm{pol}} - h\frac{N}{2} + h \langle S^z \rangle_h.
$$
Rearranging gives $0 \le \frac{1}{2} - \frac{\langle S^z \rangle_h}{N} \le \frac{E_{\mathrm{pol}} - E}{h N}$, proving the first claim. Conversely, suppose $\delta(r_s) > 0$ and pick $L_k \to \infty$ with $\delta_{L_k} := (E_{\mathrm{pol}}(L_k, r_s) - E(L_k, r_s))/N_k \to \delta(r_s)$. By spin-flip symmetry $S^z \mapsto -S^z$, $H$ admits a ground state $\psi_0$ with $\langle \psi_0, S^z \psi_0 \rangle \ge 0$, so $\inf \mathrm{spec}(H_h) \le \langle \psi_0, H_h \psi_0 \rangle \le E$. If a ground state $\psi_h$ of $H_h$ satisfied $\langle S^z \rangle_h = N_k/2$, then $\psi_h$ would be an eigenstate of $S^z$ with maximal eigenvalue $N_k/2$ (hence in $\mathcal{H}_{\mathrm{pol}}$), giving $\inf \mathrm{spec}(H_h) = \langle \psi_h, H \psi_h \rangle - h N_k/2 \ge E_{\mathrm{pol}} - h N_k/2$. Comparing the two bounds forces $h \ge 2 \delta_{L_k}$, which contradicts $h < 2\delta(r_s)$ for all sufficiently large $k$. $\square$

---

## 3. Theorem 2: 3D-Harmonic Smearing Stability Bound & Disjoint-Disk Wigner-Crystal Upper Bound

Let $c_{\mathbb{T}} := \lim_{x \to 0} \bigl(v(x) - \frac{1}{|x|}\bigr)$ be the self-Madelung constant of $\mathbb{T} = \mathbb{T}_{L,r_s}$, and let $e_{\mathrm{tri}} := \frac{1}{2} \lim_{x \to 0} \bigl(v_{\mathbb{T}_{1,1}}(x) - \frac{1}{|x|}\bigr) \approx -1.10610259$ be the triangular-lattice Madelung energy per electron at $r_s = 1$.

**Theorem 2.** *For every integer $L \ge 2$ ($N = L^2$) and every $r_s > 0$:*
1. *(Exact triangular-lattice energy on $\mathbb{T}_{L,r_s}$.)* *Placing the $N = L^2$ electrons at the sites $R_j \in \Lambda / (L\Lambda)$ yields*
   $$
   \frac{V_{\mathrm{tri}}(L, r_s)}{N} := \frac{1}{N} \sum_{1 \le i < j \le N} v(R_i - R_j) = \frac{e_{\mathrm{tri}}}{r_s} \left(1 - \frac{1}{L}\right) = \frac{e_{\mathrm{tri}}}{r_s} - \frac{1}{2} c_{\mathbb{T}}.
   $$
2. *(Self-contained 3D-harmonic smearing lower bound.)* *For every configuration $(x_1, \dots, x_N) \in \mathbb{T}^N$ and every $0 < \eta < \frac{1}{2} L a$,*
   $$
   \frac{V(x_1, \dots, x_N)}{N} \ge -\frac{3}{5\eta} - \frac{18\eta}{35 r_s^2} - \frac{1}{2} c_{\mathbb{T}}.
   $$
   *Optimizing at $\eta_* = \sqrt{\frac{7}{6}}\, r_s < \frac{1}{2} L a$ (valid for all $L \ge 2$) yields the universal unconditional lower bound*
   $$
   \frac{E(L, r_s)}{N} \ge \frac{V_{\min}(L, r_s)}{N} \ge -\frac{6\sqrt{6}}{5\sqrt{7}} \frac{1}{r_s} - \frac{1}{2} c_{\mathbb{T}},
   $$
   *where $\frac{6\sqrt{6}}{5\sqrt{7}} = \sqrt{\frac{216}{175}} \approx 1.11098412$. In particular, the finite-$L$ term $-\frac{1}{2} c_{\mathbb{T}}$ cancels identically against part (1):*
   $$
   0 \le \frac{V_{\mathrm{tri}}(L, r_s) - V_{\min}(L, r_s)}{N} \le \left(\sqrt{\frac{216}{175}} - |e_{\mathrm{tri}}|\right) \frac{1}{r_s} \approx \frac{0.004882}{r_s} \qquad (\forall L \ge 2).
   $$
3. *(Explicit disjoint-disk Wigner-crystal upper bound on $E_{\mathrm{pol}}$.)* *Let $S_3 := \sum_{(m,n) \in \mathbb{Z}^2 \setminus \{(0,0)\}} (m^2 + mn + n^2)^{-3/2} < 12$. For every $L \ge 2$ and every $r_s \ge r_* := \frac{1536}{S_3}\left(\frac{\sqrt{3}}{2\pi}\right)^{1/2} < 105$,*
   $$
   \frac{E_{\mathrm{pol}}(L, r_s)}{N} \le \frac{V_{\mathrm{tri}}(L, r_s)}{N} + \frac{C_{\mathrm{WC}}}{r_s^{3/2}}, \qquad C_{\mathrm{WC}} := \sqrt{6 S_3}\left(\frac{\sqrt{3}}{2\pi}\right)^{3/4} < \frac{17}{5}.
   $$
   *Consequently, unconditionally for all $r_s \ge 105$,*
   $$
   0 \le \delta(r_s) \le \left(\sqrt{\frac{216}{175}} - |e_{\mathrm{tri}}|\right)\frac{1}{r_s} + \frac{17}{5\, r_s^{3/2}},
   $$
   *and whenever $V_{\min}(L, r_s) = V_{\mathrm{tri}}(L, r_s)$ (universal optimality of $\Lambda$ on $\mathbb{T}$), the $O(1/r_s)$ term cancels identically to give $0 \le \delta(r_s) \le \frac{17}{5\, r_s^{3/2}}$ for all $r_s \ge 105$.*

### Proof of Theorem 2

**(1)** By scaling $\mathbb{T}_{L,r_s} = L r_s \mathbb{T}_{1,1}$, we have $v_{\mathbb{T}_{L,r_s}}(x) = (L r_s)^{-1} v_{\mathbb{T}_{1,1}}(x/(L r_s))$, whence $c_{\mathbb{T}} = \frac{2 e_{\mathrm{tri}}}{L r_s}$. For the $N = L^2$ lattice sites $R_j \in \Lambda/(L\Lambda)$, orthogonality of characters gives $\sum_{j=1}^N e^{-i q \cdot R_j} = N \mathbf{1}_{q \in \Lambda^*}$ for $q \in \mathbb{T}^*$. Since $N/|\mathbb{T}_{L,r_s}| = 1/|\mathbb{T}_{1,r_s}|$,
$$
\sum_{j=1}^N v_{\mathbb{T}_{L,r_s}}(x - R_j) = \frac{1}{|\mathbb{T}_{1,r_s}|} \sum_{q \in \Lambda^* \setminus \{0\}} \frac{2\pi}{|q|} e^{i q \cdot x} = v_{\mathbb{T}_{1,r_s}}(x).
$$
Subtracting $v_{\mathbb{T}_{L,r_s}}(x)$ and letting $x \to 0$ (the $1/|x|$ singularities cancel identically) gives
$$
\sum_{j \ne 0} v(R_j) = \lim_{x \to 0} \bigl[\bigl(v_{\mathbb{T}_{1,r_s}}(x) - |x|^{-1}\bigr) - \bigl(v_{\mathbb{T}_{L,r_s}}(x) - |x|^{-1}\bigr)\bigr] = \frac{2 e_{\mathrm{tri}}}{r_s} - c_{\mathbb{T}} = \frac{2 e_{\mathrm{tri}}}{r_s}\left(1 - \frac{1}{L}\right).
$$
By lattice translation invariance, $V_{\mathrm{tri}}(L, r_s)/N = \frac{1}{2} \sum_{j \ne 0} v(R_j) = \frac{e_{\mathrm{tri}}}{r_s}(1 - 1/L) = \frac{e_{\mathrm{tri}}}{r_s} - \frac{1}{2} c_{\mathbb{T}}$.

**(2)** Lift $v(x)$ to the slab $\mathbb{T} \times \mathbb{R}$ by setting
$$
V_{3D}(x, z) := \frac{1}{|\mathbb{T}|} \sum_{q \in \mathbb{T}^* \setminus \{0\}} \frac{2\pi}{|q|} e^{-|q||z|} e^{i q \cdot x}
= \frac{1}{|\mathbb{T}|} \sum_{q \in \mathbb{T}^* \setminus \{0\}} \int_{-\infty}^\infty \frac{dk_z}{2\pi} \frac{4\pi}{|q|^2 + k_z^2} e^{i(q \cdot x + k_z z)}.
$$
Clearly $V_{3D}(x, 0) = v(x)$. Using $(|q|^2 - \partial_z^2)\bigl(\frac{2\pi}{|q|} e^{-|q||z|}\bigr) = 4\pi \delta(z)$ in the sense of distributions on $\mathbb{T} \times \mathbb{R}$, we obtain
$$
-\Delta_{x,z} V_{3D}(x, z) = 4\pi \delta(z) \left(\delta_{\mathbb{T}}(x) - \frac{1}{|\mathbb{T}|}\right).
$$
Now define $\Phi(x, z) := V_{3D}(x, z) - \frac{2\pi}{|\mathbb{T}|}|z|$. Since $-\partial_z^2 |z| = -2\delta(z)$, the background term cancels identically:
$$
-\Delta_{x,z} \Phi(x, z) = 4\pi \delta_{\mathbb{T}}(x) \delta(z) \ge 0.
$$
Thus $\Phi$ is **superharmonic** on all of $\mathbb{T} \times \mathbb{R}$, and $\Phi(x, z) - (|x|^2 + z^2)^{-1/2}$ is **harmonic** on the 3D ball $B_{L a}^{3D}(0,0)$ (which contains no other lattice point of $L\Lambda \times \{0\}$).

Let $w_\eta(x, z) := \frac{3}{4\pi \eta^3} \mathbf{1}_{\{|x|^2 + z^2 \le \eta^2\}}$ be the normalized uniform probability density on the 3D ball of radius $\eta \in (0, \frac{1}{2} L a)$. By the 3D superharmonic mean-value inequality applied twice, for every $x \in \mathbb{T} \setminus \{0\}$,
$$
v(x) = \Phi(x, 0) \ge (w_\eta * w_\eta * \Phi)(x, 0) = (w_\eta * w_\eta * V_{3D})(x, 0) - \frac{2\pi}{|\mathbb{T}|} \mathbb{E}[|Z_1 - Z_2|],
$$
where $Z_1, Z_2$ are independent $z$-coordinates of uniform points in $B_\eta^{3D}$. By exact polynomial integration of the marginal density $f(z) = \frac{3}{4\eta^3}(\eta^2 - z^2)$ on $[-\eta, \eta]$,
$$
\mathbb{E}[|Z_1 - Z_2|] = 2 \int_{-\eta}^\eta dz_1\, f(z_1) \int_{-\eta}^{z_1} dz_2\, f(z_2) (z_1 - z_2) = \frac{18}{35}\, \eta.
$$
Summing the inequality over all $i \ne j$ and dividing by $2$ gives
$$
V(x_1, \dots, x_N) \ge \frac{1}{2} \sum_{i,j=1}^N (w_\eta * w_\eta * V_{3D})(x_i - x_j, 0) - \frac{N}{2}(w_\eta * w_\eta * V_{3D})(0, 0) - \frac{N(N-1)}{2} \frac{2\pi}{|\mathbb{T}|} \frac{18}{35}\eta.
$$
The double sum is manifestly nonnegative by Fourier positivity:
$$
\sum_{i,j=1}^N (w_\eta * w_\eta * V_{3D})(x_i - x_j, 0) = \frac{1}{|\mathbb{T}|} \sum_{q \ne 0} \int_{-\infty}^\infty \frac{dk_z}{2\pi} \frac{4\pi}{|q|^2 + k_z^2} |\hat{w}_\eta(q, k_z)|^2 \left| \sum_{j=1}^N e^{i q \cdot x_j} \right|^2 \ge 0.
$$
For the diagonal term, $(w_\eta * w_\eta * V_{3D})(0, 0) = (w_\eta * w_\eta * \Phi)(0, 0) + \frac{2\pi}{|\mathbb{T}|} \frac{18}{35}\eta$. Since $\mathrm{supp}(w_\eta * w_\eta) = \overline{B_{2\eta}^{3D}(0,0)} \subset B_{La}^{3D}(0,0)$ and $\Phi - (|x|^2 + z^2)^{-1/2}$ is harmonic on $B_{La}^{3D}(0,0)$, the 3D harmonic mean-value theorem yields
$$
(w_\eta * w_\eta * \Phi)(0, 0) = \left(w_\eta * w_\eta * \frac{1}{|\cdot|}\right)(0, 0) + c_{\mathbb{T}} = \frac{6}{5\eta} + c_{\mathbb{T}},
$$
using the classical electrostatic self-energy $\frac{6}{5\eta}$ of a uniform 3D ball of radius $\eta$. Combining the two $\frac{18}{35}\eta$ terms ($\frac{N}{2} + \frac{N(N-1)}{2} = \frac{N^2}{2}$) and using $|\mathbb{T}| = N \pi r_s^2$ (so $\frac{N^2}{2}\frac{2\pi}{|\mathbb{T}|} = \frac{N}{r_s^2}$) gives
$$
\frac{V(x_1, \dots, x_N)}{N} \ge -\frac{3}{5\eta} - \frac{18\eta}{35 r_s^2} - \frac{1}{2} c_{\mathbb{T}}.
$$
Minimizing $\frac{3}{5\eta} + \frac{18\eta}{35 r_s^2}$ gives $\eta_* = \sqrt{\frac{7}{6}}\, r_s$. For every $L \ge 2$, $\frac{1}{2} L a \ge a = \sqrt{\frac{2\pi}{\sqrt{3}}}\, r_s > \sqrt{3}\, r_s > \sqrt{\frac{7}{6}}\, r_s = \eta_*$, so $\eta_*$ is strictly admissible for all $L \ge 2$. Substituting $\eta_*$ gives $\frac{3}{5\eta_*} + \frac{18\eta_*}{35 r_s^2} = 2\sqrt{\frac{54}{175}} r_s^{-1} = \frac{6\sqrt{6}}{5\sqrt{7}} r_s^{-1}$. Since $\hat{T}_L \ge 0$, $E(L, r_s) \ge V_{\min}(L, r_s)$, completing part (2).

**(3)** For any $0 < \rho \le a/4$, define the radially symmetric $H^1$-orbital supported in the disk $B_\rho(0)$:
$$
\phi_\rho(x) := \sqrt{\frac{3}{\pi \rho^6}} (\rho^2 - |x|^2)_+.
$$
Exact radial integration gives $\|\phi_\rho\|_{L^2}^2 = 1$, $\frac{1}{2}\|\nabla \phi_\rho\|_{L^2}^2 = \frac{3}{\rho^2}$, and $\int |x|^2 |\phi_\rho(x)|^2 dx = \frac{\rho^2}{4}$. Since $2\rho \le a/2 < a$, the translates $\phi_j(x) := \phi_\rho(x - R_j)$ ($j=1,\dots,N$) have **pairwise disjoint supports** on $\mathbb{T}$, hence are strictly orthonormal. Form the fully polarized Slater determinant $\Psi_{\mathrm{pol}}(x_1,\dots,x_N) := (N!)^{-1/2} \det[\phi_j(x_k)] \in \mathcal{H}_{\mathrm{pol}}$. Because the supports are disjoint, all exchange integrals vanish identically:
$$
\frac{\langle \Psi_{\mathrm{pol}}, H \Psi_{\mathrm{pol}} \rangle}{N} = \frac{3}{\rho^2} + \frac{1}{2} \iint |\phi_\rho(x)|^2 |\phi_\rho(y)|^2 f_L(x - y)\, dx\, dy,
$$
where $f_L(u) := \sum_{j \ne 0} v(R_j + u) = v_{\mathbb{T}_{1,r_s}}(u) - v_{\mathbb{T}_{L,r_s}}(u)$ (by part (1)), with $f_L(0) = \frac{2 V_{\mathrm{tri}}(L,r_s)}{N}$.

For any $x \notin L\Lambda$, differentiating the 3D harmonic equation $\Delta_x V_{3D}(x,z) = -\partial_z^2 V_{3D}(x,z)$ and taking $z \to 0$ gives $\Delta_{\mathbb{R}^2} v_{\mathbb{T}_{L,r_s}}(x) = \sum_{R \in L\Lambda} |x - R|^{-3}$. Subtracting $\Delta v_{\mathbb{T}_{L,r_s}}$ from $\Delta v_{\mathbb{T}_{1,r_s}}$ cancels the $R = 0$ singularity identically, yielding on $B_{a}(0)$:
$$
0 < \Delta_{\mathbb{R}^2} f_L(w) = \sum_{R \in \Lambda \setminus L\Lambda} \frac{1}{|w - R|^3} \le \sum_{R \in \Lambda \setminus \{0\}} \frac{1}{|w - R|^3}.
$$
For $|w| \le 2\rho \le a/2$ and every $R \in \Lambda \setminus \{0\}$, $|R| \ge a \ge 4\rho$, so $|w - R| \ge |R| - 2\rho \ge |R|/2$, whence
$$
\sup_{|w| \le 2\rho} \Delta_{\mathbb{R}^2} f_L(w) \le 8 \sum_{R \in \Lambda \setminus \{0\}} \frac{1}{|R|^3} = \frac{8 S_3}{a^3}.
$$
By the 2D Green's identity for the radial average $\bar{f}_L(r) := \frac{1}{2\pi} \int_0^{2\pi} f_L(r e^{i\theta})\, d\theta$,
$$
\bar{f}_L(r) - f_L(0) = \frac{1}{2\pi} \int_{B_r(0)} \ln\!\left(\frac{r}{|w|}\right) \Delta_{\mathbb{R}^2} f_L(w)\, dw \le \frac{r^2}{4} \cdot \frac{8 S_3}{a^3} = \frac{2 S_3}{a^3} r^2 \qquad (0 \le r \le 2\rho).
$$
Since $u = x - y$ is radially symmetric with $\mathbb{E}[|x - y|^2] = 2 \mathbb{E}[|x|^2] = \frac{\rho^2}{2}$, the potential excess per electron is at most $\frac{1}{2} \cdot \frac{2 S_3}{a^3} \cdot \frac{\rho^2}{2} = \frac{S_3}{2 a^3} \rho^2$. Therefore,
$$
\frac{E_{\mathrm{pol}}(L, r_s)}{N} - \frac{V_{\mathrm{tri}}(L, r_s)}{N} \le \frac{3}{\rho^2} + \frac{S_3}{2 a^3} \rho^2.
$$
Choosing $\rho_* = (6 a^3 / S_3)^{1/4}$, the admissibility condition $\rho_* \le a/4$ holds iff $a \ge 1536/S_3$, i.e., $r_s \ge r_* = \frac{1536}{S_3} \sqrt{\frac{\sqrt{3}}{2\pi}}$. Grouping $\Lambda_1 \setminus \{0\}$ into hexagonal shells $k \ge 1$ (shell $k$ has $6k$ points; shell $1$ has $|R|=1$, and for $k \ge 2$, $|R| \ge k \sqrt{3}/2$),
$$
S_3 \le 6 + \sum_{k=2}^\infty \frac{6k}{(k\sqrt{3}/2)^3} = 6 + \frac{16}{\sqrt{3}} \left(\frac{\pi^2}{6} - 1\right) < 12,
$$
and $S_3 > 6 + 6/(3\sqrt{3}) + 6/8 > 7.9$ (so $r_* < 105$). Substituting $\rho_*$ yields $\frac{3}{\rho_*^2} + \frac{S_3}{2 a^3} \rho_*^2 = \sqrt{\frac{6 S_3}{a^3}} = \sqrt{6 S_3}\left(\frac{\sqrt{3}}{2\pi}\right)^{3/4} r_s^{-3/2} < \frac{17}{5} r_s^{-3/2}$. Combining with part (2) gives the stated bounds on $\delta(r_s)$. $\square$

---

## 4. Theorem 3: Exact $N=2$ No-Ferromagnetism & Plane-Wave Hartree–Fock Mean-Field No-Go

**Theorem 3.**
1. *(Exact $N=2$ singlet ground state at every density.)* *For $N = 2$ electrons on any flat two-dimensional torus $\mathbb{T}$ with Coulomb kernel $v(x) = |\mathbb{T}|^{-1} \sum_{q \ne 0} \frac{2\pi}{|q|} e^{i q \cdot x}$ and any $r_s > 0$, the ground state of $H_{N=2}(r_s)$ is a non-degenerate spin singlet ($S = 0$), and the polarized triplet ($S = 1$) lies strictly higher:*
   $$
   E_{S=0}(N=2, r_s) < E_{S=1}(N=2, r_s) \qquad \forall r_s > 0.
   $$
2. *(Exact 2D plane-wave Hartree–Fock transition & Mean-Field No-Go.)* *In the thermodynamic limit $L \to \infty$, the plane-wave Slater-determinant energies per electron of the unpolarized ($p=0$) and fully polarized ($p=1$) Fermi seas under $H(L, r_s)$ are*
   $$
   e_{\mathrm{HF}}^{\mathrm{para}}(r_s) = \frac{1}{2 r_s^2} - \frac{4\sqrt{2}}{3\pi r_s}, \qquad
   e_{\mathrm{HF}}^{\mathrm{pol}}(r_s) = \frac{1}{r_s^2} - \frac{8}{3\pi r_s},
   $$
   *giving the exact Bloch–Stoner Hartree–Fock critical density*
   $$
   r_s^{\mathrm{HF}} = \frac{3\pi(2 + \sqrt{2})}{16} \approx 2.011138,
   $$
   *above which $e_{\mathrm{HF}}^{\mathrm{pol}}(r_s) < e_{\mathrm{HF}}^{\mathrm{para}}(r_s)$. Nevertheless, for all $r_s \ge 105$, the low-density correlation deficit of polarized Hartree–Fock strictly exceeds its entire ferromagnetic polarization gain:*
   $$
   \liminf_{r_s \to \infty} r_s \left(e_{\mathrm{HF}}^{\mathrm{pol}}(r_s) - \limsup_{L \to \infty} \frac{E_{\mathrm{pol}}(L, r_s)}{N}\right) \ge |e_{\mathrm{tri}}| - \frac{8}{3\pi} > \frac{8 - 4\sqrt{2}}{3\pi} = \lim_{r_s \to \infty} r_s \bigl(e_{\mathrm{HF}}^{\mathrm{para}}(r_s) - e_{\mathrm{HF}}^{\mathrm{pol}}(r_s)\bigr).
   $$
   *In particular, no upper bound derived from plane-wave Hartree–Fock can certify $E_{\mathrm{pol}} = E$ at low density.*

### Proof of Theorem 3

**(1)** On $L^2(\mathbb{T}^2)$ (full spatial Hilbert space for $N=2$), the free heat semigroup $e^{t \Delta / 2}$ ($t > 0$) has strictly positive integral kernel $K_t(x, y) > 0$ on $\mathbb{T}^2 \times \mathbb{T}^2$, hence is positivity-improving. In two dimensions, $v(x_1 - x_2)$ has only a $1/|x_1 - x_2|$ singularity on the codimension-$2$ diagonal $\{x_1 = x_2\}$, which lies in $L^p(\mathbb{T}^2)$ for every $1 \le p < 2$ and is infinitesimally form-bounded with respect to $-\frac{1}{2}(\Delta_{x_1} + \Delta_{x_2})$. By the Trotter–Kato–Faris theorem (Reed–Simon IV, Theorem XIII.44), $e^{-t H_{N=2}}$ is positivity-improving on $L^2(\mathbb{T}^2)$ for all $t > 0$. Since $H_{N=2}$ has compact resolvent, its lowest eigenvalue $E_0 = \inf \mathrm{spec}(H_{N=2}|_{L^2(\mathbb{T}^2)})$ is simple and its normalized eigenfunction $\Psi_0$ can be chosen strictly positive almost everywhere. Because $H_{N=2}$ commutes with the exchange involution $(P_{12}\psi)(x_1, x_2) = \psi(x_2, x_1)$, $P_{12}\Psi_0$ is also a ground state, so $P_{12}\Psi_0 = \pm \Psi_0$; strict positivity $\Psi_0 > 0$ forces $P_{12}\Psi_0 = +\Psi_0$ (symmetric). Thus $\Psi_0$ pairs with the antisymmetric $S=0$ spin singlet, so $E_{S=0}(2, r_s) = E_0$. Every $S=1$ state has antisymmetric spatial part, hence is orthogonal to $\Psi_0$; by simplicity of $E_0$ and discreteness of the spectrum, $E_{S=1}(2, r_s) > E_0 = E_{S=0}(2, r_s)$.

**(2)** For a single spin species of density $n_\sigma = k_{F,\sigma}^2 / (4\pi)$ filling the 2D Fermi disk $|k| \le k_{F,\sigma}$, the kinetic energy per particle is $\frac{1}{2} \cdot \frac{1}{\pi k_{F,\sigma}^2} \int_{|k| \le k_{F,\sigma}} k^2\, d^2 k = \frac{k_{F,\sigma}^2}{4}$. Since $n = \frac{1}{\pi r_s^2}$, we have $k_{F,\mathrm{pol}} = \frac{2}{r_s}$ (giving $t_{\mathrm{pol}} = r_s^{-2}$) and $k_{F,\mathrm{para}} = \frac{\sqrt{2}}{r_s}$ (giving $t_{\mathrm{para}} = \frac{1}{2} r_s^{-2}$). The Hartree term vanishes identically because $\hat{v}(0) = 0$. The exchange energy per particle of a spin species with Fermi radius $k_F$ is
$$
e_x(k_F) = -\frac{1}{2} \cdot \frac{1}{\pi k_F^2} \iint_{|k|, |k'| \le k_F} \frac{d^2 k\, d^2 k'}{(2\pi)^2} \frac{2\pi}{|k - k'|} = -\frac{k_F}{4\pi^2} I_2, \qquad I_2 := \iint_{|u|,|v| \le 1} \frac{d^2 u\, d^2 v}{|u - v|}.
$$
To evaluate $I_2$ exactly, write $|u - v|^{-1} = \frac{1}{2\pi} \int_{\mathbb{R}^2} \frac{2\pi}{|q|} e^{i q \cdot (u-v)} \frac{d^2 q}{2\pi}$ or directly use polar coordinates in $w = u - v$: the overlap area of two unit disks separated by distance $r \in [0, 2]$ is $A(r) = 2\arccos(r/2) - r\sqrt{1 - r^2/4}$, so
$$
I_2 = \int_0^2 \frac{2\pi r\, dr}{r} A(r) = 2\pi \int_0^2 \left(2\arccos\!\frac{r}{2} - r\sqrt{1 - \frac{r^2}{4}}\right) dr = 4\pi \int_0^{\pi/2} (2\theta - 2\cos\theta\sin\theta) \sin\theta\, d\theta = \frac{16\pi}{3},
$$
where $r = 2\cos\theta$, $\int_0^{\pi/2} 2\theta \sin\theta\, d\theta = 2$, and $\int_0^{\pi/2} 2\cos\theta\sin^2\theta\, d\theta = \frac{2}{3}$, giving $4\pi(2 - \frac{2}{3}) = \frac{16\pi}{3}$. Thus $e_x(k_F) = -\frac{4 k_F}{3\pi}$, yielding $e_x^{\mathrm{pol}} = -\frac{8}{3\pi r_s}$ and $e_x^{\mathrm{para}} = -\frac{4\sqrt{2}}{3\pi r_s}$. Solving $e_{\mathrm{HF}}^{\mathrm{pol}}(r_s) = e_{\mathrm{HF}}^{\mathrm{para}}(r_s)$ gives $\frac{1}{2 r_s^2} = \frac{8 - 4\sqrt{2}}{3\pi r_s}$, hence $r_s^{\mathrm{HF}} = \frac{3\pi}{8(2 - \sqrt{2})} = \frac{3\pi(2 + \sqrt{2})}{16}$.

Finally, by Theorem 2(3), $\limsup_{L \to \infty} E_{\mathrm{pol}}(L, r_s)/N \le e_{\mathrm{tri}}/r_s + C_{\mathrm{WC}} r_s^{-3/2}$. Therefore
$$
\liminf_{r_s \to \infty} r_s \left(e_{\mathrm{HF}}^{\mathrm{pol}}(r_s) - \limsup_{L \to \infty} \frac{E_{\mathrm{pol}}(L, r_s)}{N}\right) \ge |e_{\mathrm{tri}}| - \frac{8}{3\pi} \approx 0.257276 > 0.248615 \approx \frac{8 - 4\sqrt{2}}{3\pi},
$$
since $|e_{\mathrm{tri}}| > 1.106 > 1.0975 > \frac{16 - 4\sqrt{2}}{3\pi}$. $\square$

---

## 5. Theorem 4: Exact Ring-Exchange Spin Algebra & Multi-Ring Ferromagnetic Stability

Let $\Lambda_L := \mathbb{Z}_L \times \mathbb{Z}_L$ be the $N = L^2$-site triangular torus graph ($L \ge 3$) with nearest-neighbor edge set $E(\Lambda_L)$ ($|E| = 3 L^2$), elementary triangle set $\mathcal{T}_L$ ($|\mathcal{T}_L| = 2 L^2$), elementary rhombus ($4$-cycle) set $\mathcal{R}_L$ ($|\mathcal{R}_L| = 3 L^2$), and elementary hexagon ($6$-cycle) set $\mathcal{H}_L$ ($|\mathcal{H}_L| = L^2$). For any permutation $\pi \in S_N$, let $P_\pi$ denote the unitary permutation operator on $(\mathbb{C}^2)^{\otimes N}$ permuting spin indices according to $\pi$.

**Theorem 4.**
1. *(Exact spin-$1/2$ cycle identities.)* *On $(\mathbb{C}^2)^{\otimes N}$, for any distinct sites $i, j, k$,*
   $$
   P_{ij} = \frac{1}{2} I + 2 \mathbf{S}_i \cdot \mathbf{S}_j, \qquad
   2 I - P_{ijk} - P_{ijk}^{-1} = (I - P_{ij}) + (I - P_{jk}) + (I - P_{ki}) \ge 0.
   $$
   *Consequently, summing over all $2 L^2$ elementary triangles of $\Lambda_L$ (each edge belongs to exactly $2$ triangles) yields the exact operator identity*
   $$
   \sum_{\triangle \in \mathcal{T}_L} (2 I - P_\triangle - P_\triangle^{-1}) = 2 \sum_{e \in E(\Lambda_L)} (I - P_e).
   $$
2. *(Exact 2-cycle + 3-cycle phase diagram.)* *For $H_{2,3} := J_2 \sum_{e \in E(\Lambda_L)} P_e - J_3 \sum_{\triangle \in \mathcal{T}_L} (P_\triangle + P_\triangle^{-1})$ with $J_2, J_3 \in \mathbb{R}$,*
   $$
   H_{2,3} - E_{\mathrm{FM}}(H_{2,3})\, I = (2 J_3 - J_2) \sum_{e \in E(\Lambda_L)} (I - P_e),
   $$
   *where $E_{\mathrm{FM}}(H_{2,3}) = (3 J_2 - 4 J_3) L^2$. Hence: if $2 J_3 > J_2$, the ground-state eigenspace of $H_{2,3}$ is identically the $(N+1)$-dimensional maximally polarized multiplet $S = N/2$, with exact spectral gap $\Delta_{2,3}(L) = (2 J_3 - J_2) \lambda_1(-\Delta_{\Lambda_L}) > 0$; if $2 J_3 = J_2$, $H_{2,3}$ is a scalar multiple of $I$; if $2 J_3 < J_2$, the $S = N/2$ multiplet is the highest-energy eigenspace.*
3. *(Universal $n$-cycle domination inequality.)* *For every simple $n$-cycle $C = (v_1 v_2 \dots v_n)$ ($n \ge 3$) along edges $E(C)$ of $\Lambda_L$, the exact operator inequality*
   $$
   0 \le 2 I - P_C - P_C^{-1} \le \frac{2(n - 1)^2}{n} \sum_{e \in E(C)} (I - P_e)
   $$
   *holds on $(\mathbb{C}^2)^{\otimes N}$ (and in fact in every unitary representation of $S_N$).*
4. *(Multi-ring ferromagnetic stability theorem.)* *Consider any translation-invariant ring-exchange Hamiltonian on $\Lambda_L$ ($L \ge 4$) of the form*
   $$
   H_{\mathrm{ring}} = J_2 \sum_{e} P_e - J_3 \sum_{\triangle} (P_\triangle + P_\triangle^{-1}) + \sum_{\alpha \in \mathcal{A}_{\mathrm{even}}} J_\alpha \sum_{C \in \mathcal{C}_\alpha} (P_C + P_C^{-1}) - \sum_{\beta \in \mathcal{A}_{\mathrm{odd}}} J_\beta \sum_{C \in \mathcal{C}_\beta} (P_C + P_C^{-1}),
   $$
   *with all $J_\alpha, J_\beta \ge 0$ and each orbit $\mathcal{C}_\alpha$ consisting of simple $n_\alpha$-cycles ($n_\alpha \ge 4$ even) such that each nearest-neighbor edge lies in $N_\alpha^{\mathrm{edge}}$ cycles of $\mathcal{C}_\alpha$. If*
   $$
   \gamma := 2 J_3 - J_2 - \sum_{\alpha \in \mathcal{A}_{\mathrm{even}}} \frac{2(n_\alpha - 1)^2}{n_\alpha} N_\alpha^{\mathrm{edge}} J_\alpha > 0,
   $$
   *(for 4-rhombi and 6-hexagons on $\Lambda_L$, $N_4^{\mathrm{edge}} = 4$ and $N_{6,\mathrm{hex}}^{\mathrm{edge}} = 2$, giving $\gamma = 2 J_3 - J_2 - 18 J_4 - \frac{50}{3} J_{6,\mathrm{hex}} > 0$), then*
   $$
   H_{\mathrm{ring}} - E_{\mathrm{FM}}(H_{\mathrm{ring}})\, I \ge \gamma \sum_{e \in E(\Lambda_L)} (I - P_e) \ge 0,
   $$
   *and the ground-state eigenspace of $H_{\mathrm{ring}}$ is identically the maximally polarized ferromagnetic multiplet $S = N/2$ for every $L \ge 4$.*

### Proof of Theorem 4

**(1)** On $\mathbb{C}^2 \otimes \mathbb{C}^2$, $\mathbf{S}_i \cdot \mathbf{S}_j$ has eigenvalue $+\frac{1}{4}$ on the symmetric triplet ($P_{ij} = +1$) and $-\frac{3}{4}$ on the antisymmetric singlet ($P_{ij} = -1$), which matches $\frac{1}{2} + 2\mathbf{S}_i \cdot \mathbf{S}_j$ identically. For three spin-$1/2$ particles, $P_{ijk} = P_{ij} P_{jk}$ and $P_{ijk}^{-1} = P_{jk} P_{ij}$. Using the Pauli algebra $\sigma_i^a \sigma_j^a$ (or checking directly on the $2^3 = 8$ basis states: on the $4$ states of $S = 3/2$, $P_{ijk} = P_{ijk}^{-1} = P_{ij} = P_{jk} = P_{ki} = 1$, so both sides equal $0$; on the $4$ states of $S = 1/2$, $P_{ijk} + P_{ijk}^{-1} = -1$ and $P_{ij} + P_{jk} + P_{ki} = 0$, so $2 - (-1) = 3 = 3 - 0$), we obtain $2 I - P_{ijk} - P_{ijk}^{-1} = (I - P_{ij}) + (I - P_{jk}) + (I - P_{ki})$. Since $I - P_e \ge 0$ (eigenvalues $0, 2$), this operator is positive semidefinite. On $\Lambda_L$, every edge $e$ bounds exactly two elementary triangles, so summing over $\triangle \in \mathcal{T}_L$ yields $2 \sum_e (I - P_e)$.

**(2)** Since $P_e = I - (I - P_e)$ and $P_\triangle + P_\triangle^{-1} = 2 I - (2 I - P_\triangle - P_\triangle^{-1})$, part (1) gives
$$
H_{2,3} = (|E| J_2 - 2|\mathcal{T}_L| J_3) I + (2 J_3 - J_2) \sum_{e \in E(\Lambda_L)} (I - P_e).
$$
Because $\Lambda_L$ is connected, $\ker \sum_e (I - P_e) = \bigcap_e \ker(I - P_e)$ is the totally symmetric spin subspace $\mathrm{Sym}^N(\mathbb{C}^2)$, which is precisely the $(N+1)$-dimensional $S = N/2$ multiplet. On the $1$-magnon subspace ($S^z = N/2 - 1$), $\sum_e (I - P_e)$ acts as the graph Laplacian $-\Delta_{\Lambda_L}$, whose first nonzero eigenvalue is $\lambda_1(-\Delta_{\Lambda_L}) = 4(1 - \cos(2\pi/L)) > 0$. By ferromagnetic Heisenberg positivity (or explicit $1$-magnon exactness), $\sum_e (I - P_e) \ge 0$ with kernel $\mathrm{Sym}^N(\mathbb{C}^2)$ and strictly positive gap on $\mathrm{Sym}^N(\mathbb{C}^2)^\perp$. The three cases for $2 J_3 - J_2$ follow immediately.

**(3)** Let $C = (v_1 v_2 \dots v_n)$ with edges $e_1 = (v_1, v_2), \dots, e_n = (v_n, v_1)$. Removing edge $e_n$ yields the factorization $P_C = P_{e_1} P_{e_2} \cdots P_{e_{n-1}}$. For any vector $\psi$, the telescoping identity
$$
(I - P_C)\psi = \sum_{r=1}^{n-1} P_{e_1} \cdots P_{e_{r-1}} (I - P_{e_r}) \psi,
$$
unitarity of each $P_{e_s}$, and Cauchy–Schwarz give
$$
\|(I - P_C)\psi\|^2 \le \left(\sum_{r=1}^{n-1} \|(I - P_{e_r})\psi\|\right)^2 \le (n - 1) \sum_{r=1}^{n-1} \|(I - P_{e_r})\psi\|^2.
$$
Since $\|(I - U)\psi\|^2 = \langle \psi, (2I - U - U^\dagger)\psi \rangle$ for any unitary $U$ and $P_{e_r}^\dagger = P_{e_r}$, this reads
$$
\langle \psi, (2I - P_C - P_C^{-1})\psi \rangle \le 2(n - 1) \sum_{r=1}^{n-1} \langle \psi, (I - P_{e_r})\psi \rangle.
$$
Averaging this inequality over all $n$ cyclic omissions of one edge of $C$ gives each edge $e \in E(C)$ weight $\frac{n-1}{n}$, yielding $0 \le 2 I - P_C - P_C^{-1} \le \frac{2(n-1)^2}{n} \sum_{e \in E(C)} (I - P_e)$.

**(4)** Writing $P_C + P_C^{-1} = 2 I - (2 I - P_C - P_C^{-1})$, every odd-cycle term $-J_\beta (P_C + P_C^{-1}) = -2 J_\beta I + J_\beta (2 I - P_C - P_C^{-1})$ contributes a **nonnegative** operator above its ferromagnetic value $-2 J_\beta$. Every even-cycle term $+J_\alpha (P_C + P_C^{-1}) = 2 J_\alpha I - J_\alpha (2 I - P_C - P_C^{-1})$ is bounded below by part (3):
$$
-J_\alpha \sum_{C \in \mathcal{C}_\alpha} (2 I - P_C - P_C^{-1}) \ge -J_\alpha \frac{2(n_\alpha - 1)^2}{n_\alpha} N_\alpha^{\mathrm{edge}} \sum_{e \in E(\Lambda_L)} (I - P_e).
$$
Combining with part (2) gives $H_{\mathrm{ring}} - E_{\mathrm{FM}}(H_{\mathrm{ring}}) I \ge \gamma \sum_e (I - P_e) \ge 0$. Since $\gamma > 0$ and equality holds on $\mathrm{Sym}^N(\mathbb{C}^2)$, the ground-state eigenspace is identically the $S = N/2$ multiplet. On $\Lambda_L$ ($L \ge 4$), each edge $e = (0, a_1)$ is a boundary edge of exactly $4$ elementary rhombi (spanned by $(a_1, a_2)$, $(a_1, a_2 - a_1)$, $(a_1, -a_2)$, $(a_1, a_1 - a_2)$) and $2$ elementary hexagons (centered at $a_2$ and $a_1 - a_2$), giving $\frac{2\cdot 3^2}{4}\cdot 4 = 18$ and $\frac{2\cdot 5^2}{6}\cdot 2 = \frac{50}{3}$. $\square$

---

## 6. Theorem 5: Eisenstein-Integer Torus Commensurability & Row-Sliding Parity Obstruction

Identify $\mathbb{R}^2 \cong \mathbb{C}$ with $a_1 = a$, $a_2 = a \omega$ where $\omega := e^{i\pi/3}$ ($\omega^2 - \omega + 1 = 0$), so $\Lambda = a \mathbb{Z}[\omega]$ and $\mathbb{T}_L = \mathbb{C} / (L a \mathbb{Z}[\omega])$.

**Theorem 5.** *Let $L \ge 2$ be an integer.*
1. *(Exact multiplicity of commensurate rotated triangular lattices on $\mathbb{T}_L$.)* *The distinct triangular lattices $\Lambda' = z \mathbb{Z}[\omega]$ ($z \in \mathbb{C}$, $|z| = a$) of density $1/(\pi r_s^2)$ that contain $L a \mathbb{Z}[\omega]$ (i.e., fit commensurately on $\mathbb{T}_L$ with $N = L^2$ sites and identical classical Coulomb energy $V_{\mathrm{tri}}(L, r_s)$) are in exact bijection with elements $u \in \mathbb{Z}[\omega]$ of norm $N(u) = L^2$ modulo the $6$ units $\{\pm 1, \pm \omega, \pm \omega^2\}$, via $\Lambda_u = (L a / u) \mathbb{Z}[\omega]$. Their exact count is*
   $$
   \mathcal{M}(L) = \prod_{\substack{p^e \| L \\ p \equiv 1 \pmod 3}} (2e + 1).
   $$
   *In particular, $\mathcal{M}(L) = 1$ (unique commensurate triangular lattice up to translation) if and only if $L$ has no prime factor $p \equiv 1 \pmod 3$.*
2. *(Exact permutation-sign parity of global translation vs. single-row sliding.)* *On the $N = L^2$ lattice sites $(j, k) \in \mathbb{Z}_L \times \mathbb{Z}_L$:*
   - *The global lattice translation $T_{\mathrm{global}}(j, k) := (j + 1 \bmod L,\, k)$ is a product of $L$ disjoint $L$-cycles, and its sign in $S_{L^2}$ is*
     $$
     \operatorname{sgn}(T_{\mathrm{global}}) = (-1)^{L(L-1)} = +1 \qquad (\forall L \ge 2).
     $$
   - *The single-row slide $T_{\mathrm{row}}(j, k) := (j + 1 \bmod L,\, k)$ if $k = 0$ and $(j, k)$ otherwise is a single $L$-cycle, and its sign in $S_{L^2}$ (even modulo any power of $T_{\mathrm{global}}$) is*
     $$
     \operatorname{sgn}(T_{\mathrm{row}} T_{\mathrm{global}}^m) = (-1)^{L - 1} = \begin{cases} -1 & \text{if } L \text{ is even (antiferromagnetic)}, \\ +1 & \text{if } L \text{ is odd (ferromagnetic)}. \end{cases}
     $$

### Proof of Theorem 5

**(1)** A lattice $\Lambda' = z \mathbb{Z}[\omega]$ has covolume $|z|^2 \frac{\sqrt{3}}{2} = \pi r_s^2$ iff $|z| = a$, and satisfies $L a \mathbb{Z}[\omega] \subset z \mathbb{Z}[\omega]$ iff $u := L a / z \in \mathbb{Z}[\omega]$. The condition $|z| = a$ is equivalent to $N(u) = |u|^2 = L^2$. Two such elements $u, u' \in \mathbb{Z}[\omega]$ define the same lattice $(L a / u)\mathbb{Z}[\omega] = (L a / u')\mathbb{Z}[\omega]$ iff $u'/u$ is a unit of $\mathbb{Z}[\omega]$ (i.e., in $\{\pm 1, \pm \omega, \pm \omega^2\}$).

Since $\mathbb{Z}[\omega]$ is a Euclidean domain (hence a UFD), factor $L = 3^a \prod_{q \equiv 2\,(3)} q^{b_q} \prod_{p \equiv 1\,(3)} p^{e_p}$ in $\mathbb{Z}$. In $\mathbb{Z}[\omega]$:
- $3 = -\omega^2 (1 - \omega)^2$ is the square of the unique (up to units) ramified prime $\pi_3 = 1 - \omega$ of norm $3$, so any $u$ with $N(u) = L^2$ must be divisible by $\pi_3^{2a} \sim 3^a$ (1 choice up to units);
- each rational prime $q \equiv 2 \pmod 3$ is inert in $\mathbb{Z}[\omega]$ with norm $q^2$, so $u$ must be divisible by $q^{b_q}$ (1 choice up to units);
- each rational prime $p \equiv 1 \pmod 3$ splits into two non-associate conjugate primes $p = \pi_p \bar{\pi}_p$ of norm $p$, so the prime factorization of $u$ may include $\pi_p^j \bar{\pi}_p^{2e_p - j}$ for any $j \in \{0, 1, \dots, 2e_p\}$, giving $2 e_p + 1$ distinct choices up to units.

By unique factorization, the total number of non-associate $u \in \mathbb{Z}[\omega]$ with $N(u) = L^2$ is $\mathcal{M}(L) = \prod_{p^e \| L,\, p \equiv 1\,(3)} (2e + 1)$. Clearly $\mathcal{M}(L) = 1$ iff no prime $p \equiv 1 \pmod 3$ divides $L$. Every $\Lambda_u$ is obtained from $\Lambda$ by a Euclidean rotation of angle $-\arg(u)$, hence has identical periodic Coulomb energy $V_{\mathrm{tri}}(L, r_s)$.

**(2)** Each $L$-cycle in $S_{L^2}$ has sign $(-1)^{L-1}$. For $T_{\mathrm{global}}$, the $L$ rows $k = 0, \dots, L-1$ form $L$ disjoint $L$-cycles, so $\operatorname{sgn}(T_{\mathrm{global}}) = ((-1)^{L-1})^L = (-1)^{L(L-1)} = +1$ since $L(L-1)$ is always even. For $T_{\mathrm{row}}$, row $k = 0$ is a single $L$-cycle and all other $L(L-1)$ sites are fixed points, so $\operatorname{sgn}(T_{\mathrm{row}}) = (-1)^{L-1}$. Since $\operatorname{sgn}(T_{\mathrm{global}}) = +1$, multiplying by any power $T_{\mathrm{global}}^m$ leaves the sign unchanged. $\square$

---

## 7. Theorem 6: Exact Conditional Reduction Theorem for the Task and Milestones 1–2

We now isolate the exact mathematical bridge from the microscopic Coulomb Hamiltonian $H(L, r_s)$ to Milestone 1, Milestone 2, and the full Task $\delta(r_s) = 0$.

**Theorem 6 (Exact Conditional Reduction).** *Fix $r_s > 0$ and $L \ge 4$ ($N = L^2$). Suppose there exists an $SU(2)$-invariant $2^N$-dimensional subspace $\mathcal{V}_L \subset \mathcal{H}_F$ (carrying the standard $S_N$ spin-$1/2$ representation $(\mathbb{C}^2)^{\otimes N}$ via a unitary intertwining map $W_L: (\mathbb{C}^2)^{\otimes N} \to \mathcal{V}_L$) such that the projected effective Hamiltonian $H_{\mathrm{eff}} := W_L^* H(L, r_s) W_L$ takes the ring-exchange form*
$$
H_{\mathrm{eff}} = E_0(L, r_s) I + H_{\mathrm{ring}}(L, r_s) + R_L,
$$
*where $H_{\mathrm{ring}}$ is as in Theorem 4(4) and $R_L$ is a self-adjoint remainder, and suppose the full ground-state energy obeys the complement floor*
$$
E(L, r_s) \ge \inf \mathrm{spec}(H_{\mathrm{eff}}) - N \varepsilon_L(r_s) \qquad (\varepsilon_L(r_s) \ge 0).
$$
*Then:*
1. *(Exact spin-splitting sandwich.)* *Let $E_{\mathrm{FM}}(H_{\mathrm{ring}})$ be the eigenvalue of $H_{\mathrm{ring}}$ on $S = N/2$. Then*
   $$
   0 \le \frac{E_{\mathrm{pol}}(L, r_s) - E(L, r_s)}{N} \le \frac{E_{\mathrm{FM}}(H_{\mathrm{ring}}) - \inf \mathrm{spec}(H_{\mathrm{ring}})}{N} + \frac{2 \|R_L\|}{N} + \varepsilon_L(r_s).
   $$
2. *(Reduction to Milestone 1.)* *If there exist $c > 0$ and $r_0 < \infty$ such that for all $r_s \ge r_0$,*
   $$
   \limsup_{L \to \infty} \left( 3|J_2| + 4|J_3| + \sum_{\alpha} \frac{2|\mathcal{C}_\alpha|}{N} |J_\alpha| + \sum_{\beta} \frac{2|\mathcal{C}_\beta|}{N} |J_\beta| + \frac{\|R_L\|}{N} + \varepsilon_L(r_s) \right) \le e^{-c\sqrt{r_s}},
   $$
   *then $\delta(r_s) \le 4 e^{-c\sqrt{r_s}}$ for all $r_s \ge r_0$ (establishing Milestone 1).*
3. *(Reduction to the full Task $\delta(r_s) = 0$.)* *If for all $r_s \ge r_0$ and all sufficiently large $L$, the Theorem 4(4) stability inequality $\gamma(L, r_s) > 0$ holds AND $\limsup_{L \to \infty} (\frac{2\|R_L\|}{N} + \varepsilon_L(r_s)) = 0$, then $\delta(r_s) = 0$ for all $r_s \ge r_0$.*
4. *(Reduction to Milestone 2 at fixed $L \ge 8$ with $\mathcal{M}(L) = 1$.)* *For fixed $L \ge 8$ with no prime factor $p \equiv 1 \pmod 3$, if the strict gap domination condition*
   $$
   \gamma(L, r_s) \lambda_1(-\Delta_{\Lambda_L}) > 2\|R_L\| + N \varepsilon_L(r_s)
   $$
   *holds for all sufficiently large $r_s$, then for all sufficiently large $r_s$, every ground state of $H(L, r_s)$ on $\mathcal{H}_F$ has total spin $S = N/2$.*

### Proof of Theorem 6

**(1)** Because $W_L$ intertwines $SU(2)$, the $S = N/2$ subspace $\mathrm{Sym}^N(\mathbb{C}^2)$ maps into $\mathcal{H}_{\mathrm{pol}}$. By the variational principle,
$$
E_{\mathrm{pol}}(L, r_s) \le \inf_{\psi \in \mathrm{Sym}^N(\mathbb{C}^2),\, \|\psi\|=1} \langle \psi, H_{\mathrm{eff}} \psi \rangle \le E_0(L, r_s) + E_{\mathrm{FM}}(H_{\mathrm{ring}}) + \|R_L\|.
$$
On the other hand, $\inf \mathrm{spec}(H_{\mathrm{eff}}) \ge E_0(L, r_s) + \inf \mathrm{spec}(H_{\mathrm{ring}}) - \|R_L\|$, so the complement floor gives
$$
E(L, r_s) \ge E_0(L, r_s) + \inf \mathrm{spec}(H_{\mathrm{ring}}) - \|R_L\| - N \varepsilon_L(r_s).
$$
Subtracting the two inequalities and dividing by $N$ yields part (1).

**(2)** Since $\|P_C\| = 1$ for every permutation, $|E_{\mathrm{FM}}(H_{\mathrm{ring}}) - \inf \mathrm{spec}(H_{\mathrm{ring}})| \le 2 \|H_{\mathrm{ring}}\| \le 2 N (3|J_2| + 4|J_3| + \sum_\alpha \frac{2|\mathcal{C}_\alpha|}{N}|J_\alpha| + \sum_\beta \frac{2|\mathcal{C}_\beta|}{N}|J_\beta|)$. Substituting into part (1) and taking $\limsup_{L \to \infty}$ gives $\delta(r_s) \le 4 e^{-c\sqrt{r_s}}$.

**(3)** By Theorem 4(4), $\gamma(L, r_s) > 0$ implies $E_{\mathrm{FM}}(H_{\mathrm{ring}}) = \inf \mathrm{spec}(H_{\mathrm{ring}})$ identically, so part (1) reduces to $0 \le (E_{\mathrm{pol}} - E)/N \le 2\|R_L\|/N + \varepsilon_L(r_s)$. Taking $\limsup_{L \to \infty}$ gives $\delta(r_s) = 0$.

**(4)** Suppose $\psi \in \mathcal{H}_{F, S}$ is a normalized state with $S < N/2$. Let $E_{< N/2}(H_{\mathrm{eff}}) := \inf \mathrm{spec}(H_{\mathrm{eff}}|_{\mathrm{Sym}^N(\mathbb{C}^2)^\perp})$. By Theorem 4(2,4), on $\mathrm{Sym}^N(\mathbb{C}^2)^\perp$, $H_{\mathrm{ring}} - E_{\mathrm{FM}}(H_{\mathrm{ring}}) I \ge \gamma \sum_e (I - P_e) \ge \gamma \lambda_1(-\Delta_{\Lambda_L}) I$. Hence
$$
E_{< N/2}(H_{\mathrm{eff}}) \ge E_0 + E_{\mathrm{FM}}(H_{\mathrm{ring}}) + \gamma \lambda_1(-\Delta_{\Lambda_L}) - \|R_L\|.
$$
Applying the same complement floor on the $S < N/2$ sector gives
$$
\min_{S < N/2} E_S(L, r_s) \ge E_{< N/2}(H_{\mathrm{eff}}) - N \varepsilon_L(r_s) \ge E_{\mathrm{pol}}(L, r_s) + \gamma \lambda_1(-\Delta_{\Lambda_L}) - 2\|R_L\| - N \varepsilon_L(r_s) > E_{\mathrm{pol}}(L, r_s),
$$
so the ground state of $H(L, r_s)$ lies strictly in the $S = N/2$ sector. $\square$

---

## 8. Exact Isolation of the Remaining Open Gap

Theorems 1–6 establish every algebraic, electrostatic, mean-field, geometric, and effective-spin component of **PC-90854** unconditionally, and show that the remaining open obstruction to the full Task (and Milestones 1–2) is strictly **analytic**: proving a uniform-in-$L$ (or, for Milestone 2, fixed-$L$) semiclassical tunneling reduction from the full $2N$-dimensional Coulomb Schrödinger operator $H(L, r_s)$ to the low-energy spin manifold $\mathcal{V}_L$ with certified exponential control on the tunneling actions $S_3 < S_2, S_4, \dots$, the remainder $\|R_L\|/N$, and the phonon/excited-sector complement floor $\varepsilon_L(r_s)$.
