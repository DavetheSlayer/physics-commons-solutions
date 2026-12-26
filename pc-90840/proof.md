# PC-90840: Rigorous Structural Theorems and Exact Conditional Reduction for the Compact U(1) Dirac Spin Liquid at Large N

## 0. Scope and Honest Status

This document establishes **five unconditional mathematical theorems** (Theorems 1–5) for the exact two-dimensional compact $U(1)$ lattice gauge theory with $N$ even flavours of massless fermions and exact Gauss law $Q_r = 0$ defined in Physics Commons problem **PC-90840** (Issue #6364), together with an **Exact Conditional Reduction Theorem** (Theorem 6) that isolates the minimal remaining uniform-in-$L$ analytical inputs needed to prove the Milestone and full Task.

**Honest status: Partial progress.** Neither the Milestone (existence of an algebraic ground-state phase for $J$ in a non-empty open interval $I_N \subset (0,\infty)$ at large even $N$) nor the full Task (exponents in $[4-\varepsilon, 4+\varepsilon]$) is claimed as solved. The remaining open analytical barrier—controlling the dynamical compact $U(1)$ gauge fluctuations (including monopoles) uniformly in $L \to \infty$ at fixed $(N, J)$ to verify hypotheses (H1)–(H3) of Theorem 6—is stated explicitly and precisely.

---

## 1. Exact Model, Physical Hilbert Space, and Observables

Let $L \ge 4$ be even and $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$, with sites $r = (r_1, r_2)$, unit vectors $e_1 = (1,0)$, $e_2 = (0,1)$, oriented links $\ell = (r, r+e_j)$ ($2L^2$ links in total), and elementary plaquettes $p$ indexed by their lower-left corner $r$ ($L^2$ plaquettes in total). Let $N \ge 2$ be even.

- **Matter:** Canonical fermion operators $c_{r\alpha}, c_{r\alpha}^*$ ($\alpha = 1, \dots, N$, $r \in \Lambda_L$) acting on the finite-dimensional Fock space $\mathcal{F}_L$ ($\dim \mathcal{F}_L = 2^{N L^2}$), satisfying $\{c_{r\alpha}, c_{s\beta}^*\} = \delta_{rs}\delta_{\alpha\beta}$ and $\{c_{r\alpha}, c_{s\beta}\} = 0$. Write $n_{r\alpha} := c_{r\alpha}^* c_{r\alpha}$ and $n_r := \sum_{\alpha=1}^N n_{r\alpha}$.
- **Gauge field:** On each link $\ell$, $\mathcal{H}_\ell = L^2(\mathbb{R}/2\pi\mathbb{Z})$ with unitary multiplication operator $(U_\ell \psi)(\theta) = e^{i\theta_\ell}\psi(\theta)$ and self-adjoint electric field $E_\ell = -i\partial/\partial\theta_\ell$ of spectrum $\mathbb{Z}$, satisfying $[E_\ell, U_{\ell'}] = \delta_{\ell\ell'} U_\ell$. Let $\mathcal{H}_L^{\rm gauge} = \bigotimes_\ell \mathcal{H}_\ell \cong L^2((\mathbb{R}/2\pi\mathbb{Z})^{2L^2})$ and $\mathcal{H}_L = \mathcal{F}_L \otimes \mathcal{H}_L^{\rm gauge}$.

For $J > 0$, the Hamiltonian on $\mathcal{H}_L$ is
$$
H_L = H_E + H_F + H_B,
$$
where
$$
H_E = \frac{JN}{8}\sum_\ell E_\ell^2, \qquad
H_F = -\sum_{r, j, \alpha}\bigl(c_{r\alpha}^* U_{(r, r+e_j)} c_{r+e_j,\alpha} + \mathrm{h.c.}\bigr), \qquad
H_B = \frac{N}{2}\sum_p \cos\Theta_p,
$$
with plaquette flux $\Theta_p = \theta_{(r, r+e_1)} + \theta_{(r+e_1, r+e_1+e_2)} - \theta_{(r+e_2, r+e_1+e_2)} - \theta_{(r, r+e_2)}$.

Define the discrete lattice divergence $(\operatorname{div} E)(r) := \sum_{j=1,2}\bigl(E_{(r,r+e_j)} - E_{(r-e_j,r)}\bigr)$ and the Gauss operators
$$
Q_r := (\operatorname{div} E)(r) - \sum_{\alpha=1}^N \bigl(n_{r\alpha} - \tfrac{1}{2}\bigr) = (\operatorname{div} E)(r) - \bigl(n_r - \tfrac{N}{2}\bigr).
$$
Since $N$ is even, $N/2 \in \mathbb{Z}$, so each $Q_r$ has spectrum $\mathbb{Z}$. The operators $\{Q_r\}_{r \in \Lambda_L}$ mutually commute and commute individually with $H_E$, $H_F$, and $H_B$. Let
$$
\mathcal{H}_L^{\rm phys} := \bigcap_{r \in \Lambda_L} \ker Q_r \subset \mathcal{H}_L,
$$
with orthogonal projector $P_{\rm phys} = \prod_{r \in \Lambda_L} \int_0^{2\pi} \frac{dA_0(r)}{2\pi}\, e^{i A_0(r) Q_r}$. Summing $Q_r = 0$ over $r \in \Lambda_L$ telescopes $\sum_r (\operatorname{div} E)(r) = 0$, so every state in $\mathcal{H}_L^{\rm phys}$ lies at exact half filling $\sum_r n_r = N L^2 / 2$. Since $H_E \ge 0$ has compact resolvent on $\mathcal{H}_L^{\rm gauge}$ and $H_F + H_B$ is bounded ($\|H_F\| \le 4NL^2$, $\|H_B\| \le \frac{N}{2}L^2$), $H_L|_{\mathcal{H}_L^{\rm phys}}$ is bounded below with compact resolvent and finite-dimensional ground-state eigenspace. Let $\langle \cdot \rangle_L$ denote the normalized trace over this ground-state eigenspace.

The gauge-invariant $SU(N)$ spin, spin correlation, bond operator, and connected bond correlation are
$$
S^\alpha_\beta(r) := c_{r\alpha}^* c_{r\beta} - \frac{\delta_{\alpha\beta}}{N} n_r, \qquad
C_L(x) := \frac{1}{N^2}\sum_{\alpha,\beta=1}^N \langle S^\alpha_\beta(0) S^\beta_\alpha(x)\rangle_L,
$$
$$
D_j(r) := \frac{1}{N^2}\sum_{\alpha,\beta=1}^N S^\alpha_\beta(r) S^\beta_\alpha(r+e_j), \qquad
B_{L,jk}(x) := \langle D_j(0) D_k(x)\rangle_L - \langle D_j(0)\rangle_L \langle D_k(x)\rangle_L.
$$
For any link $\ell = (r, r+e_j)$, denote the gauge-invariant link hopping operator by
$$
K_\ell := \sum_{\alpha=1}^N c_{r\alpha}^* U_\ell c_{r+e_j,\alpha}, \qquad K_\ell^* = \sum_{\alpha=1}^N c_{r+e_j,\alpha}^* U_\ell^* c_{r\alpha}.
$$
Let $\epsilon_r := (-1)^{r_1 + r_2}$ denote the bipartite sublattice sign on $\Lambda_L$ ($L$ even).

---

## 2. Theorem 1: Exact $SU(N)$ Casimir–Gauss Identity, Gauge-Invariant Fierz Kinetic–Bond Identity, and Sharp Universal Bounds

**Theorem 1.** *For every even $L \ge 4$, every even $N \ge 2$, and every $J > 0$:*

1. *(Exact Casimir–Gauss identity)* At every site $r \in \Lambda_L$, on the full Fock space $\mathcal{F}_L$,
   $$
   \frac{1}{N^2}\sum_{\alpha,\beta=1}^N S^\alpha_\beta(r) S^\beta_\alpha(r)
   = \frac{N+1}{N^3}\, n_r(N - n_r)
   = \frac{N+1}{4N} - \frac{N+1}{N^3}\bigl(n_r - \tfrac{N}{2}\bigr)^2.
   $$
   On $\mathcal{H}_L^{\rm phys}$, where $n_r - N/2 = (\operatorname{div} E)(r)$, this yields
   $$
   C_L(0) = \frac{N+1}{4N} - \frac{N+1}{N^3}\bigl\langle (\operatorname{div} E(0))^2\bigr\rangle_L \in \left[0,\; \frac{N+1}{4N}\right].
   $$
   Moreover, the total $SU(N)$ generators $S^\alpha_\beta(\mathrm{tot}) := \sum_{r \in \Lambda_L} S^\alpha_\beta(r)$ commute with $H_L$ and with every $Q_r$, and the total Casimir $C_2^{\rm tot} := \sum_{\alpha,\beta} S^\alpha_\beta(\mathrm{tot}) S^\beta_\alpha(\mathrm{tot}) \ge 0$ implies the exact sum rule
   $$
   \sum_{x \in \Lambda_L} C_L(x) = \frac{1}{N^2 L^2}\langle C_2^{\rm tot}\rangle_L \ge 0.
   $$

2. *(Exact gauge-invariant Fierz kinetic–bond identity and sharp operator bounds)* For every oriented link $\ell = (r, r+e_j)$, on $\mathcal{H}_L$,
   $$
   D_j(r)
   = \frac{1}{N^2} n_r - \frac{1}{N^3} n_r n_{r+e_j} - \frac{1}{N^2} K_\ell K_\ell^*
   = \frac{1}{2N^2}(n_r + n_{r+e_j}) - \frac{1}{N^3} n_r n_{r+e_j} - \frac{1}{2N^2}\bigl(K_\ell K_\ell^* + K_\ell^* K_\ell\bigr).
   $$
   As a self-adjoint operator on $\mathcal{H}_L$, $D_j(r)$ satisfies the sharp two-sided operator inequality
   $$
   -\frac{N+1}{4N} I \;\le\; D_j(r) \;\le\; \frac{1}{4N} I.
   $$
   Both endpoints are attained: $-\frac{N+1}{4N}$ on an $SU(N)$-singlet dimer of two half-filled sites ($n_r = n_{r+e_j} = N/2$), and $+\frac{1}{4N}$ on the aligned half-filled product state $|1,\dots,N/2\rangle_r \otimes |1,\dots,N/2\rangle_{r+e_j}$.

3. *(Universal correlation bounds)* For every $x \in \Lambda_L$ and $j, k \in \{1, 2\}$,
   $$
   |C_L(x)| \le C_L(0) \le \frac{N+1}{4N}, \qquad
   |B_{L,jk}(x)| \le \left(\frac{N+1}{4N}\right)^2.
   $$

### Proof of Theorem 1

**(1)** Expand $\sum_{\alpha,\beta} S^\alpha_\beta(r) S^\beta_\alpha(r) = \sum_{\alpha,\beta} c_{r\alpha}^* c_{r\beta} c_{r\beta}^* c_{r\alpha} - \frac{1}{N} n_r^2$, using $\sum_\alpha S^\alpha_\alpha(r) = 0$. Since $c_{r\beta} c_{r\beta}^* = 1 - n_{r\beta}$ and $c_{r\alpha}^* n_{r\beta} c_{r\alpha} = (1 - \delta_{\alpha\beta}) n_{r\alpha} n_{r\beta}$ (because $c_{r\alpha}^2 = 0$),
$$
\sum_{\alpha,\beta} c_{r\alpha}^* c_{r\beta} c_{r\beta}^* c_{r\alpha}
= \sum_{\alpha,\beta} c_{r\alpha}^* (1 - n_{r\beta}) c_{r\alpha}
= N n_r - \sum_{\alpha \neq \beta} n_{r\alpha} n_{r\beta}
= N n_r - n_r(n_r - 1) = n_r(N + 1 - n_r).
$$
Subtracting $\frac{1}{N} n_r^2$ gives
$$
\sum_{\alpha,\beta} S^\alpha_\beta(r) S^\beta_\alpha(r)
= n_r(N + 1 - n_r) - \frac{1}{N} n_r^2
= \frac{N+1}{N} n_r(N - n_r).
$$
Dividing by $N^2$ and noting $n_r(N - n_r) = \frac{N^2}{4} - (n_r - \frac{N}{2})^2$ yields the first identity; restricting to $\mathcal{H}_L^{\rm phys}$ substitutes $n_r - \frac{N}{2} = (\operatorname{div} E)(r)$. Because $0 \le n_r \le N$, $0 \le n_r(N - n_r) \le N^2/4$.

Since $S^\alpha_\beta(\mathrm{tot})$ rotates the flavour index $\alpha$ identically at all sites while $n_r$, $K_\ell$, $E_\ell$, and $\Theta_p$ are flavour-singlet contractions, $[S^\alpha_\beta(\mathrm{tot}), H_L] = [S^\alpha_\beta(\mathrm{tot}), Q_r] = 0$. Using $S^\alpha_\beta(r)^* = S^\beta_\alpha(r)$, $C_2^{\rm tot} = \sum_{\alpha,\beta} S^\alpha_\beta(\mathrm{tot})^* S^\alpha_\beta(\mathrm{tot}) \ge 0$. By translation invariance of $\langle \cdot \rangle_L$, $\frac{1}{N^2 L^2}\langle C_2^{\rm tot}\rangle_L = \sum_{x \in \Lambda_L} C_L(x) \ge 0$.

**(2)** Let $u = r$ and $v = r + e_j$ ($u \neq v$). Since $c_{u\beta}$ anticommutes with both $c_{v\beta}^*$ and $c_{v\alpha}$, moving $c_{u\beta}$ past $c_{v\beta}^* c_{v\alpha}$ incurs sign $+1$:
$$
\sum_{\alpha,\beta} c_{u\alpha}^* c_{u\beta} c_{v\beta}^* c_{v\alpha}
= \sum_{\alpha,\beta} c_{u\alpha}^* c_{v\beta}^* c_{v\alpha} c_{u\beta}
= \sum_{\alpha,\beta} c_{u\alpha}^* (\delta_{\alpha\beta} - c_{v\alpha} c_{v\beta}^*) c_{u\beta}
= n_u - \sum_{\alpha,\beta} c_{u\alpha}^* c_{v\alpha} c_{v\beta}^* c_{u\beta}.
$$
Inserting $1 = U_\ell U_\ell^*$ (as $U_\ell$ commutes with all fermions) turns the last term into $-K_\ell K_\ell^*$. Subtracting $\frac{1}{N} n_u n_v$ and dividing by $N^2$ gives
$$
D_j(r) = \frac{1}{N^2} n_u - \frac{1}{N^3} n_u n_v - \frac{1}{N^2} K_\ell K_\ell^*.
$$
Interchanging $u \leftrightarrow v$ (which leaves $D_j(r)$ invariant because $[S^\alpha_\beta(u), S^\beta_\alpha(v)] = 0$) gives $D_j(r) = \frac{1}{N^2} n_v - \frac{1}{N^3} n_u n_v - \frac{1}{N^2} K_\ell^* K_\ell$; averaging the two yields the symmetric form.

For the sharp operator upper bound, note that $n_u$ and $n_v$ commute with $D_j(r)$ and with each other. Restricting to any joint eigenspace $(n_u = a, n_v = b)$ with $a, b \in \{0, 1, \dots, N\}$, the positivity $K_\ell K_\ell^* \ge 0$ and $K_\ell^* K_\ell \ge 0$ imply
$$
D_j(r) \le \frac{1}{N^2}\min(a, b) - \frac{1}{N^3} a b = \frac{\min(a,b)\bigl(N - \max(a,b)\bigr)}{N^3} \le \frac{\min(a,b)\bigl(N - \min(a,b)\bigr)}{N^3} \le \frac{(N/2)^2}{N^3} = \frac{1}{4N}.
$$
For the lower bound, Cauchy–Schwarz on the Hilbert–Schmidt inner product of $S^\alpha_\beta(u)$ and $S^\alpha_\beta(v)$ gives, for any unit vector $\psi$,
$$
|\langle \psi, D_j(r)\psi\rangle|
\le \sqrt{\left\langle \psi, \frac{1}{N^2}\sum_{\alpha,\beta} S^\alpha_\beta(u) S^\beta_\alpha(u)\psi\right\rangle \left\langle \psi, \frac{1}{N^2}\sum_{\alpha,\beta} S^\alpha_\beta(v) S^\beta_\alpha(v)\psi\right\rangle}
\le \frac{N+1}{4N}.
$$
On the aligned state $|1,\dots,N/2\rangle_u \otimes |1,\dots,N/2\rangle_v$, $n_u = n_v = N/2$ and $K_\ell = K_\ell^* = 0$ by Pauli exclusion, giving $D_j(r) = \frac{1}{4N}$. On the $SU(N)$ singlet of $\Lambda^{N/2}(\mathbb{C}^N) \otimes \Lambda^{N/2}(\mathbb{C}^N)$, $S^\alpha_\beta(u) + S^\alpha_\beta(v) = 0$, so $D_j(r) = -\frac{1}{N^2}\sum_{\alpha,\beta} S^\alpha_\beta(u) S^\beta_\alpha(u) = -\frac{N+1}{4N}$.

**(3)** By Cauchy–Schwarz on the ground-state trace and translation invariance, $|C_L(x)| \le \sqrt{C_L(0) C_L(0)} = C_L(0) \le \frac{N+1}{4N}$. Similarly, since $\|D_j(r)\| \le \frac{N+1}{4N}$, $\operatorname{Var}_L(D_j(0)) \le \langle D_j(0)^2\rangle_L \le (\frac{N+1}{4N})^2$, and Cauchy–Schwarz for covariance gives $|B_{L,jk}(x)| \le \sqrt{\operatorname{Var}_L(D_j(0))\operatorname{Var}_L(D_k(x))} \le (\frac{N+1}{4N})^2$. $\blacksquare$

*(Verified by exact rational certificates P01–P04 and negative controls N01–N03.)*

---

## 3. Theorem 2: Exact Euclidean Sign-Freeness with Gauss Law and Universal Bipartite Antiferromagnetic Sign Law

**Theorem 2.** *For every even $L \ge 4$, every even $N \ge 2$, every $J > 0$, and every inverse temperature $\beta > 0$:*

1. *(Exact sign-free Euclidean representation on $\mathcal{H}_L^{\rm phys}$)* For every integer $M \ge 1$ ($\Delta\tau := \beta/M$), define the Trotterized physical thermal operator
   $$
   T_{L,\beta,M} := P_{\rm phys}\bigl(e^{-\Delta\tau H_E}\, e^{-\Delta\tau H_B}\, e^{-\Delta\tau H_F}\bigr)^M.
   $$
   Then $T_{L,\beta,M} \to P_{\rm phys} e^{-\beta H_L}$ in trace norm as $M \to \infty$, and for every finite $M \ge 1$,
   $$
   \operatorname{Tr}_{\mathcal{H}_L^{\rm phys}}(T_{L,\beta,M})
   = \int_{(\mathbb{R}/2\pi\mathbb{Z})^{2 M L^2}} d\theta \int_{(\mathbb{R}/2\pi\mathbb{Z})^{L^2}} \frac{dA_0}{(2\pi)^{L^2}}\;
   W_{\rm gauge}(\theta, A_0)\,\bigl[\mathcal{D}(\theta, A_0)\bigr]^N,
   $$
   where:
   - $W_{\rm gauge}(\theta, A_0) > 0$ is strictly positive for every $(\theta, A_0)$, given by the product of compact $U(1)$ heat kernels $K_{\Delta\tau JN/8} > 0$ (with pure-gauge shift $(dA_0)_\ell = A_0(r+e_j) - A_0(r)$ on the final slice) and magnetic Boltzmann weights $\exp(-\Delta\tau \frac{N}{2}\sum_{t,p} \cos\Theta_p^{(t)}) > 0$;
   - $\mathcal{D}(\theta, A_0) := e^{\frac{i}{2}\sum_r A_0(r)}\det\bigl(I + U_{\rm tot}(\theta, A_0)\bigr)$ is **strictly real** for every $(\theta, A_0)$, where $U_{\rm tot}(\theta, A_0) := e^{-i A_0} \prod_{t=M-1}^{0} e^{-\Delta\tau h(\theta^{(t)})}$ and $h(\theta)$ is the single-flavour $L^2 \times L^2$ hopping matrix.
   Since $N$ is even, $[\mathcal{D}(\theta, A_0)]^N \ge 0$, so the normalized Euclidean measure $\mu_{L,\beta,M}^{(N,J)}$ is a **bona fide probability measure** on gauge configurations (no sign problem even with the exact Gauss law $Q_r = 0$).

2. *(Exact bipartite Green's function identity and antiferromagnetic sign law)* For every $(\theta, A_0)$ with $\mathcal{D}(\theta, A_0) \neq 0$, the equal-time single-flavour Green's function $G(\theta, A_0) := (I + U_{\rm tot})^{-1} U_{\rm tot}$ satisfies
   $$
   \epsilon\, G(\theta, A_0)^T\, \epsilon = I - \overline{G(\theta, A_0)},
   $$
   where $\epsilon = \operatorname{diag}(\epsilon_r)$. In particular, $\operatorname{Re} G_{rr}(\theta, A_0) = \frac{1}{2}$ for every site $r$, and for every $x \neq 0$,
   $$
   -G_{0,x}(\theta, A_0)\, G_{x,0}(\theta, A_0) = (-1)^{x_1 + x_2}\,|G_{0,x}(\theta, A_0)|^2.
   $$
   Averaging over $\mu_{L,\beta,M}^{(N,J)}$, taking $M \to \infty$, and then taking $\beta \to \infty$ gives, for **every** $x \in \Lambda_L$, **every** even $L \ge 4$, **every** even $N \ge 2$, and **every** $J > 0$:
   $$
   (-1)^{x_1 + x_2}\, C_L(x) \;\ge\; 0.
   $$
   In particular, $\langle D_j(0)\rangle_L = C_L(e_j) \le 0$ (antiferromagnetic nearest-neighbour spin correlation), $C_L(x) \ge 0$ on the even sublattice ($x_1 + x_2$ even), and $C_L(x) \le 0$ on the odd sublattice ($x_1 + x_2$ odd).

### Proof of Theorem 2

**(1) Trotter trace-norm convergence and pure-gauge positivity.** Since $H_E \ge 0$ is self-adjoint with compact resolvent and $H_B + H_F$ is bounded self-adjoint, the Kato–Trotter product formula converges in trace norm: $(e^{-\Delta\tau H_E} e^{-\Delta\tau H_B} e^{-\Delta\tau H_F})^M \to e^{-\beta H_L}$ in $\mathcal{S}_1(\mathcal{H}_L)$ as $M \to \infty$. Multiplying by the bounded orthogonal projector $P_{\rm phys}$ (which commutes with $H_E, H_B, H_F$ individually) preserves trace-norm convergence.

Insert $M$ resolutions of the identity in the link-angle basis $|\theta^{(t)}\rangle \in \mathcal{H}_L^{\rm gauge}$ ($t = 0, \dots, M-1$, with $\theta^{(M)} := \theta^{(0)}$) and expand $P_{\rm phys} = \int \frac{dA_0}{(2\pi)^{L^2}} e^{i\sum_r A_0(r)(\operatorname{div} E)(r)} e^{-i\sum_{r,\alpha} A_0(r)(n_{r\alpha} - 1/2)}$. By discrete summation by parts on the torus $\Lambda_L$,
$$
\sum_{r \in \Lambda_L} A_0(r)(\operatorname{div} E)(r) = -\sum_{\ell=(r,r+e_j)} (A_0(r+e_j) - A_0(r)) E_\ell = -\sum_\ell (dA_0)_\ell E_\ell.
$$
Since $E_\ell = -i\partial/\partial\theta_\ell$ generates angle translations, $e^{-i\sum_\ell (dA_0)_\ell E_\ell} |\theta\rangle = |\theta - dA_0\rangle$ with zero complex phase. For any $\alpha > 0$ and $\phi \in \mathbb{R}/2\pi\mathbb{Z}$, the heat kernel on $S^1$ satisfies, by the Poisson summation formula,
$$
K_\alpha(\phi) := \langle \phi | e^{-\alpha E^2} | 0 \rangle
= \frac{1}{2\pi}\sum_{m \in \mathbb{Z}} e^{-\alpha m^2 + i m \phi}
= \frac{1}{\sqrt{4\pi\alpha}}\sum_{n \in \mathbb{Z}} \exp\!\left(-\frac{(\phi + 2\pi n)^2}{4\alpha}\right) > 0.
$$
Hence the gauge weight
$$
W_{\rm gauge}(\theta, A_0)
:= \left[\prod_{t=0}^{M-2} \prod_\ell K_{\Delta\tau JN/8}\bigl(\theta_\ell^{(t+1)} - \theta_\ell^{(t)}\bigr)\right]
\left[\prod_\ell K_{\Delta\tau JN/8}\bigl(\theta_\ell^{(0)} - \theta_\ell^{(M-1)} + (dA_0)_\ell\bigr)\right]
\exp\!\left(-\Delta\tau\frac{N}{2}\sum_{t=0}^{M-1}\sum_p \cos\Theta_p^{(t)}\right)
$$
is strictly positive for all $(\theta, A_0)$.

**(2) Exact reality of $\mathcal{D}(\theta, A_0)$ and Green's function symmetry.** For fixed $(\theta, A_0)$, the $N$ fermion flavours are decoupled and identical, so
$$
\operatorname{Tr}_{\mathcal{F}_L}\!\left(e^{-i\sum_{r,\alpha} A_0(r)(n_{r\alpha} - 1/2)} \prod_{t=M-1}^0 e^{-\Delta\tau H_F(\theta^{(t)})}\right)
= \left[e^{\frac{i}{2}\sum_r A_0(r)} \det\bigl(I + U_{\rm tot}(\theta, A_0)\bigr)\right]^N = [\mathcal{D}(\theta, A_0)]^N.
$$
Each single-flavour hopping matrix $h(\theta^{(t)})$ is Hermitian ($h^T = \overline{h}$) and bipartite ($\epsilon h \epsilon = -h$), whence $\epsilon h^T \epsilon = -\overline{h}$ and $\operatorname{Tr}(h) = 0$. Setting $B_t := e^{-\Delta\tau h(\theta^{(t)})}$, we have $\det(B_t) = 1$ and $\epsilon B_t^T \epsilon = e^{+\Delta\tau \overline{h(\theta^{(t)})}} = \overline{B_t}^{-1}$. Since $\epsilon$ commutes with the diagonal matrix $e^{-i A_0}$ and both transposition and inversion reverse matrix-product order,
$$
\epsilon\, U_{\rm tot}^T\, \epsilon
= (\epsilon B_0^T \epsilon)\cdots (\epsilon B_{M-1}^T \epsilon)\, e^{-i A_0}
= \overline{B_0}^{-1}\cdots \overline{B_{M-1}}^{-1} \bigl(\overline{e^{-i A_0}}\bigr)^{-1}
= \bigl(\overline{e^{-i A_0} B_{M-1}\cdots B_0}\bigr)^{-1}
= \overline{U_{\rm tot}}^{-1}.
$$
Also $\det(U_{\rm tot}) = \det(e^{-iA_0})\prod_t \det(B_t) = e^{-i\sum_r A_0(r)}$, so $\det(\overline{U_{\rm tot}})^{-1} = e^{-i\sum_r A_0(r)}$. Taking determinants in $\epsilon(I + U_{\rm tot}^T)\epsilon = I + \overline{U_{\rm tot}}^{-1}$ gives
$$
\det(I + U_{\rm tot})
= \det(I + U_{\rm tot}^T)
= \det(I + \overline{U_{\rm tot}}^{-1})
= \det(\overline{U_{\rm tot}})^{-1}\det(I + \overline{U_{\rm tot}})
= e^{-i\sum_r A_0(r)}\,\overline{\det(I + U_{\rm tot})}.
$$
Multiplying by $e^{\frac{i}{2}\sum_r A_0(r)}$ yields $\mathcal{D}(\theta, A_0) = \overline{\mathcal{D}(\theta, A_0)} \in \mathbb{R}$. Since $N$ is even, $[\mathcal{D}(\theta, A_0)]^N \ge 0$.

For any $(\theta, A_0)$ with $\det(I + U_{\rm tot}) \neq 0$, the single-flavour Green's function $G = (I + U_{\rm tot})^{-1} U_{\rm tot} = U_{\rm tot}(I + U_{\rm tot})^{-1}$ satisfies
$$
\epsilon G^T \epsilon
= \epsilon U_{\rm tot}^T (I + U_{\rm tot}^T)^{-1} \epsilon
= \overline{U_{\rm tot}}^{-1}\bigl(I + \overline{U_{\rm tot}}^{-1}\bigr)^{-1}
= \bigl(I + \overline{U_{\rm tot}}\bigr)^{-1}
= I - \overline{G}.
$$
On the diagonal ($r = s$), $G_{rr} = 1 - \overline{G_{rr}} \implies \operatorname{Re} G_{rr} = \frac{1}{2}$. For $x \neq 0$, taking the $(0, x)$ entry gives $\epsilon_0 \epsilon_x G_{x,0} = -\overline{G_{0,x}}$, so $-G_{0,x} G_{x,0} = \epsilon_0 \epsilon_x |G_{0,x}|^2 = (-1)^{x_1 + x_2} |G_{0,x}|^2$.

Inside each fixed background $(\theta, A_0)$, Wick's theorem for $N$ identical independent flavours gives, for every $x \neq 0$,
$$
C(x; \theta, A_0) := \frac{1}{N^2}\sum_{\alpha,\beta} \langle S^\alpha_\beta(0) S^\beta_\alpha(x)\rangle_{\theta, A_0}
= -\left(1 - \frac{1}{N^2}\right) G_{0,x}(\theta, A_0) G_{x,0}(\theta, A_0)
= (-1)^{x_1 + x_2}\left(1 - \frac{1}{N^2}\right) |G_{0,x}(\theta, A_0)|^2.
$$
Integrating against the non-negative probability measure $\mu_{L,\beta,M}^{(N,J)}$ yields $(-1)^{x_1+x_2} C_{L,\beta,M}(x) \ge 0$ for every $M \ge 1$ and $\beta > 0$. Taking $M \to \infty$ (trace-norm convergence) and then $\beta \to \infty$ (finite-dimensional ground space of $H_L|_{\mathcal{H}_L^{\rm phys}}$) preserves the non-strict inequality and proves $(-1)^{x_1+x_2} C_L(x) \ge 0$. $\blacksquare$

*(Verified by exact rational $\mathbb{Q}[i]$ certificates P05–P08 and negative controls N04–N06, N12. Negative control N12 also proves why untruncated $L^2(S^1)$ is essential: truncating $|E_\ell| \le 1$ produces a negative kernel at small $\alpha$.)*

---

## 4. Theorem 3: Exact Quantum-Fluctuation Energy Lower Bound, Hellmann–Feynman Concavity, and Flux-Fluctuation Bounds

Let $e_L(N, J) := \frac{E_0(H_L|_{\mathcal{H}_L^{\rm phys}})}{N L^2}$ be the ground-state energy per flavour per site, and let $e_{\pi, L} := \frac{1}{L^2} E_0(h(\bar\theta_\pi))$ be the exact single-flavour half-filled ground-state energy per site in the Lieb $\pi$-flux background ($\bar\Theta_p = \pi$ on every plaquette $p$).

**Theorem 3.** *For every even $L \ge 4$, every even $N \ge 2$, and every $J > 0$:*

1. *(Exact plaquette circulation SOS inequality and circle uncertainty lower bound)* Define the plaquette electric circulation $P_p := \frac{1}{4}\sum_{\ell \in \partial p} s_{p,\ell} E_\ell$, where $s_{p,\ell} \in \{+1, -1\}$ are the link orientation signs in $\Theta_p = \sum_{\ell \in \partial p} s_{p,\ell}\theta_\ell$. Then $[\Theta_p, P_p] = i$ and the exact sum-of-squares operator identity holds:
   $$
   \frac{1}{2}\sum_\ell E_\ell^2 - \sum_p P_p^2
   = \frac{1}{16}\sum_p \sum_{\{\ell, \ell'\} \subset \partial p} \bigl(s_{p,\ell} E_\ell - s_{p,\ell'} E_{\ell'}\bigr)^2 \;\ge\; 0.
   $$
   Consequently,
   $$
   e_L(N, J) \;\ge\; e_{\pi, L} - \frac{1}{2} + \Delta_{\rm q}(J), \qquad
   \Delta_{\rm q}(J) := \inf_{u \in [0, 1)}\left(\frac{1 - u}{2} + \frac{J u^2}{16(1 - u^2)}\right) > 0,
   $$
   and $\Delta_{\rm q}(J)$ admits the explicit closed-form algebraic lower bound valid for all $J > 0$:
   $$
   \Delta_{\rm q}(J) \;\ge\; \max\!\left(\frac{\sqrt{J}}{4} - \frac{J}{16},\;\; \frac{1}{2} - \frac{1}{J}\right) > 0.
   $$

2. *(Hellmann–Feynman concavity and exact electric-field upper bound)* The function $J \mapsto e_L(N, J)$ is concave, non-decreasing, and satisfies $e_L(N, J) \le 0$ for all $J > 0$. At every differentiable point $J > 0$, $\frac{\partial e_L}{\partial J} = \frac{1}{4}\langle E_\ell^2\rangle_L$, and for every $J > 0$,
   $$
   0 \le \langle E_\ell^2\rangle_L \le \frac{4}{J}\left(\frac{1}{2} - e_{\pi, L}\right).
   $$

3. *(Strict magnetic flux fluctuation)* For every $J > 0$, the plaquette flux cannot freeze at $\pi$:
   $$
   \langle 1 + \cos\Theta_p\rangle_L \;\ge\; \frac{\bigl(\langle \cos\Theta_p\rangle_L\bigr)^2}{8\langle E_\ell^2\rangle_L}
   \quad (\text{whenever } \langle E_\ell^2\rangle_L > 0),
   $$
   and in particular $\langle 1 + \cos\Theta_p\rangle_L > 0$ strictly for all $J > 0$.

### Proof of Theorem 3

**(1)** For each plaquette $p$, $[\Theta_p, P_p] = \frac{1}{4}\sum_{\ell \in \partial p} s_{p,\ell}^2 [\theta_\ell, E_\ell] = \frac{1}{4}\cdot 4 \cdot i = i$. Because every link $\ell$ belongs to exactly two plaquettes, $\sum_p \sum_{\ell \in \partial p} E_\ell^2 = 2\sum_\ell E_\ell^2$. On each plaquette $p$, the 4-term Lagrange identity gives
$$
\frac{1}{4}\sum_{\ell \in \partial p} E_\ell^2 - P_p^2
= \frac{1}{16}\left[4\sum_{\ell \in \partial p} (s_{p,\ell} E_\ell)^2 - \left(\sum_{\ell \in \partial p} s_{p,\ell} E_\ell\right)^2\right]
= \frac{1}{16}\sum_{\{\ell, \ell'\} \subset \partial p} (s_{p,\ell} E_\ell - s_{p,\ell'} E_{\ell'})^2 \ge 0.
$$
Summing over all $p$ gives $\frac{1}{2}\sum_\ell E_\ell^2 - \sum_p P_p^2 \ge 0$, hence
$$
H_E + H_B = \frac{JN}{8}\sum_\ell E_\ell^2 + \frac{N}{2}\sum_p \cos\Theta_p
\;\ge\; \sum_p \left(\frac{JN}{4} P_p^2 + \frac{N}{2}\cos\Theta_p\right).
$$
By Lieb's flux-phase theorem (1994), for every fixed gauge configuration $\theta \in (\mathbb{R}/2\pi\mathbb{Z})^{2L^2}$, $H_F(\theta) \ge N L^2 e_{\pi, L}$ on $\mathcal{F}_L$. Therefore, on any normalized ground state $\psi \in \mathcal{H}_L^{\rm phys}$ (which is in the domain of $H_E$, hence smooth enough for integration by parts on $S^1$),
$$
e_L(N, J) \ge e_{\pi, L} + \frac{1}{L^2}\sum_p \left(\frac{J}{4}\langle P_p^2\rangle_\psi + \frac{1}{2}\langle \cos\Theta_p\rangle_\psi\right).
$$
Now apply the Heisenberg–Robertson uncertainty inequality to the self-adjoint operators $P_p$ and $\sin\Theta_p$: since $[P_p, \sin\Theta_p] = -i\cos\Theta_p$, we have $\langle P_p^2\rangle \langle \sin^2\Theta_p\rangle \ge \frac{1}{4}\langle \cos\Theta_p\rangle^2$. Let $u := -\langle \cos\Theta_p\rangle_\psi \in [-1, 1]$. If $u \le 0$, then $\frac{J}{4}\langle P_p^2\rangle + \frac{1}{2}\langle \cos\Theta_p\rangle \ge 0 = -\frac{1}{2} + \frac{1}{2} \ge -\frac{1}{2} + \Delta_{\rm q}(J)$. If $u \in (0, 1)$, Jensen's inequality gives $\langle \cos^2\Theta_p\rangle \ge u^2$, so $\langle \sin^2\Theta_p\rangle = 1 - \langle \cos^2\Theta_p\rangle \le 1 - u^2$, whence $\langle P_p^2\rangle \ge \frac{u^2}{4(1 - u^2)}$ (note $u = 1$ is impossible in the domain of $P_p$, as $\sin\Theta_p = 0$ a.e. cannot occur in $H^1(S^1)$). Thus
$$
\frac{J}{4}\langle P_p^2\rangle + \frac{1}{2}\langle \cos\Theta_p\rangle \ge -\frac{1}{2} + \frac{1-u}{2} + \frac{J u^2}{16(1 - u^2)} \ge -\frac{1}{2} + \Delta_{\rm q}(J).
$$
For the closed-form lower bounds on $f(u) := \frac{1-u}{2} + \frac{J u^2}{16(1 - u^2)}$ ($u \in [0, 1)$):
- Since $1 - u^2 \le 1$, $f(u) - (\frac{1}{2} - \frac{1}{J}) \ge -\frac{u}{2} + \frac{J u^2}{16} + \frac{1}{J} = \frac{(J u - 4)^2}{16 J} \ge 0$.
- Setting $\delta := 1 - u \in (0, 1]$, we have $1 - u^2 = \delta(2 - \delta) \le 2\delta$ and $u^2 = (1-\delta)^2 \ge 1 - 2\delta$, so
  $$
  f(u) - \left(\frac{\sqrt{J}}{4} - \frac{J}{16}\right)
  \ge \frac{\delta}{2} + \frac{J(1 - 2\delta)}{32\delta} - \frac{\sqrt{J}}{4} + \frac{J}{16}
  = \frac{(4\delta - \sqrt{J})^2}{32\delta} \ge 0.
  $$
For $0 < J \le 4$, $\frac{\sqrt{J}}{4} - \frac{J}{16} \ge \frac{\sqrt{J}}{8} > 0$; for $J \ge 4$, $\frac{1}{2} - \frac{1}{J} \ge \frac{1}{4} > 0$.

**(2)** Since $e_L(N, J) = \inf_{\|\psi\|=1, \psi \in \mathcal{H}_L^{\rm phys}} \frac{1}{N L^2}\langle \psi, (H_F + H_B + J \frac{N}{8}\sum_\ell E_\ell^2)\psi\rangle$ is an infimum of affine functions of $J$ with non-negative slopes, $J \mapsto e_L(N, J)$ is concave and non-decreasing, with superdifferential containing $\frac{1}{N L^2}\cdot \frac{N}{8}\cdot 2L^2 \langle E_\ell^2\rangle_L = \frac{1}{4}\langle E_\ell^2\rangle_L$. Taking any trial state $|\Psi_0\rangle \in \mathcal{H}_0 := \{E_\ell = 0\;\forall\ell,\; n_r = N/2\;\forall r\} \subset \mathcal{H}_L^{\rm phys}$ gives $\langle \Psi_0, H_L \Psi_0\rangle = 0$ (since $H_E = 0$, while $H_F$ and $H_B$ shift $E_\ell$ by $\pm 1$ and have zero diagonal matrix elements on $\mathcal{H}_0$), so $e_L(N, J) \le 0$. By concavity from $J = 0$, $\frac{1}{4}\langle E_\ell^2\rangle_L \le \frac{e_L(N, J) - e_L(N, 0^+)}{J} \le \frac{0 - (e_{\pi, L} - 1/2)}{J}$, proving $\langle E_\ell^2\rangle_L \le \frac{4}{J}(\frac{1}{2} - e_{\pi, L})$.

**(3)** By translation invariance and $\sum_p P_p^2 \le \frac{1}{2}\sum_\ell E_\ell^2$ ($L^2$ plaquettes and $2L^2$ links), $\langle P_p^2\rangle_L \le \langle E_\ell^2\rangle_L$. Since $\sin^2\Theta_p = (1 - \cos\Theta_p)(1 + \cos\Theta_p) \le 2(1 + \cos\Theta_p)$, the uncertainty inequality gives $2\langle 1 + \cos\Theta_p\rangle_L \langle E_\ell^2\rangle_L \ge \frac{1}{4}(\langle \cos\Theta_p\rangle_L)^2$, i.e. $\langle 1 + \cos\Theta_p\rangle_L \ge \frac{(\langle \cos\Theta_p\rangle_L)^2}{8\langle E_\ell^2\rangle_L}$. If $\langle 1 + \cos\Theta_p\rangle_L = 0$, then $\cos\Theta_p = -1$ a.e., forcing $\langle P_p^2\rangle_L = \infty$, impossible for a finite-energy ground state. $\blacksquare$

*(Verified by exact rational certificates P09–P10 and negative controls N07–N08.)*

---

## 5. Theorem 4: Exact Strong-Coupling $1/J$ Reduction to the $SU(N)$ Antiferromagnet and Energy Bracket

Consider the strong-coupling decomposition $H_L = H_0 + V$ on $\mathcal{H}_L^{\rm phys}$, where $H_0 = H_E = \frac{JN}{8}\sum_\ell E_\ell^2$ and $V = H_F + H_B$.

**Theorem 4.** *For every even $L \ge 4$ and every even $N \ge 2$:*

1. *(Ground subspace and exact gap of $H_0$)* The kernel of $H_0$ on $\mathcal{H}_L^{\rm phys}$ is $\mathcal{H}_0 = \{E_\ell = 0\;\forall\ell,\; n_r = N/2\;\forall r\}$ of dimension $\binom{N}{N/2}^{L^2}$, and the spectral gap of $H_0|_{\mathcal{H}_L^{\rm phys}}$ above $0$ is exactly $\Delta_0 = \frac{JN}{8}$. Let $P_0$ be the orthogonal projector onto $\mathcal{H}_0$ and $Q_0 = I - P_0$.

2. *(Exact second-order Schrieffer–Wolff effective Hamiltonian)* We have $P_0 V P_0 = 0$, and the exact second-order effective Hamiltonian $H_{\rm eff}^{(2)} := -P_0 V Q_0 H_0^{-1} Q_0 V P_0$ on $\mathcal{H}_0$ is the antiferromagnetic $SU(N)$ Heisenberg model:
   $$
   H_{\rm eff}^{(2)}
   = \frac{16 N}{J}\sum_\ell D_\ell - \left(\frac{8}{J} + \frac{N}{4J}\right) L^2\, P_0
   = \frac{16}{JN}\sum_{\langle r, r'\rangle}\sum_{\alpha,\beta=1}^N S^\alpha_\beta(r) S^\beta_\alpha(r') - \frac{32 + N}{4J} L^2\, P_0.
   $$
   (More generally, on any bipartite graph with $|E|$ links and $|P|$ elementary 4-plaquettes, $H_{\rm eff}^{(2)} = \frac{16 N}{J}\sum_\ell D_\ell - \bigl(\frac{4|E|}{J} + \frac{N|P|}{4J}\bigr) P_0$.)

3. *(Exact second-order energy bracket on $\mathcal{H}_0$)* On $\Lambda_L$, the ground-state energy per flavour per site of $H_{\rm eff}^{(2)}$ satisfies
   $$
   -\frac{1}{J}\left(\frac{33}{4} + \frac{16}{N}\right)
   \;\le\; \frac{E_0(H_{\rm eff}^{(2)})}{N L^2}
   \;\le\; -\frac{1}{J}\left(\frac{9}{4} + \frac{10}{N}\right),
   $$
   where the upper bound is attained by a columnar $SU(N)$-singlet dimer-covering (VBS) state $|\Psi_{\rm VBS}\rangle \in \mathcal{H}_0$ and the lower bound is the Anderson link-wise bound.

### Proof of Theorem 4

**(1)** $H_0 = 0$ on $\mathcal{H}_L^{\rm phys}$ iff $E_\ell = 0$ for all $\ell$, which by $Q_r = 0$ forces $n_r = N/2$ at every site $r$. Each site then carries the $\binom{N}{N/2}$-dimensional antisymmetric $SU(N)$ representation $\Lambda^{N/2}(\mathbb{C}^N)$. Since $E_\ell \in \mathbb{Z}$, any state in $\mathcal{H}_0^\perp$ has $\sum_\ell E_\ell^2 \ge 1$, and $\sum_\ell E_\ell^2 = 1$ is realized by exciting a single link $\ell = (r, r+e_j)$ to $E_\ell = +1$ with $n_r = N/2 + 1$, $n_{r+e_j} = N/2 - 1$ (valid since $N \ge 2$). Hence $\Delta_0 = \frac{JN}{8}$.

**(2)** Each term of $H_F$ changes a single link $E_\ell$ from $0$ to $\pm 1$ (eigenvalue of $H_0$ is $\frac{JN}{8}$), whereas each term of $H_B = \frac{N}{4}\sum_p (U_{\partial p} + U_{\partial p}^*)$ changes all 4 links around plaquette $p$ from $0$ to $\pm 1$ (eigenvalue of $H_0$ is $4 \cdot \frac{JN}{8} = \frac{JN}{2}$). Thus $P_0 V P_0 = 0$, and the intermediate states of $H_F P_0$ (1 excited link) are orthogonal to those of $H_B P_0$ (4 excited links), so cross terms vanish identically:
$$
H_{\rm eff}^{(2)}
= -\frac{8}{JN} P_0 H_F^2 P_0 - \frac{2}{JN} P_0 H_B^2 P_0.
$$
For $P_0 H_F^2 P_0$, only pairs of hops on the same link $\ell$ in opposite directions return to $E_\ell = 0$, giving $P_0 H_F^2 P_0 = \sum_\ell P_0(K_\ell K_\ell^* + K_\ell^* K_\ell)P_0$. By Theorem 1(2), on $\mathcal{H}_0$ (where $n_r = n_{r+e_j} = N/2$),
$$
K_\ell K_\ell^* + K_\ell^* K_\ell = 2N^2\left(\frac{1}{4N} - D_\ell\right) = \frac{N}{2} - 2N^2 D_\ell.
$$
Hence $-\frac{8}{JN} P_0 H_F^2 P_0 = \frac{16 N}{J}\sum_\ell D_\ell - \frac{4|E|}{J} P_0$. For $P_0 H_B^2 P_0$, only $U_{\partial p} U_{\partial p}^* + U_{\partial p}^* U_{\partial p} = 2$ on the same plaquette $p$ returns to $\mathcal{H}_0$, giving $P_0 H_B^2 P_0 = \frac{N^2}{16}\cdot 2 |P| P_0 = \frac{N^2 |P|}{8} P_0$, hence $-\frac{2}{JN} P_0 H_B^2 P_0 = -\frac{N |P|}{4J} P_0$. Substituting $|E| = 2L^2$ and $|P| = L^2$ yields the stated formula.

**(3)** For the upper bound, partition $\Lambda_L$ into $L^2/2$ disjoint horizontal dimers and take $|\Psi_{\rm VBS}\rangle \in \mathcal{H}_0$ to be the product of $SU(N)$ singlets on each dimer. By Theorem 1(2), $\langle D_\ell\rangle_{\rm VBS} = -\frac{N+1}{4N}$ on the $L^2/2$ dimer links and $0$ on the remaining $3L^2/2$ links (since each single-site spin has expectation $0$ in a singlet), giving
$$
\frac{\langle \Psi_{\rm VBS}, H_{\rm eff}^{(2)} \Psi_{\rm VBS}\rangle}{N L^2}
= \frac{16 N \cdot \frac{1}{2}\cdot (-\frac{N+1}{4N}) - (8 + \frac{N}{4})}{N}
= -\frac{1}{J}\left(\frac{9}{4} + \frac{10}{N}\right).
$$
For the lower bound, applying $D_\ell \ge -\frac{N+1}{4N}$ from Theorem 1(2) to all $2L^2$ links yields
$$
\frac{E_0(H_{\rm eff}^{(2)})}{N L^2}
\ge \frac{16 N \cdot 2 \cdot (-\frac{N+1}{4N}) - (8 + \frac{N}{4})}{N}
= -\frac{1}{J}\left(\frac{33}{4} + \frac{16}{N}\right). \quad \blacksquare
$$

*(Verified by exact rational $16 \times 16$ matrix certificate P11, bracket certificate P12, and negative control N09.)*

---

## 6. Theorem 5: Exact Static $J = 0$ $\pi$-Flux Dirac Spin Liquid Baseline (Algebraic Decay with Exact Exponent 4)

Set $J = 0$ and fix the Lieb $\pi$-flux gauge background $\bar\theta$ in Landau gauge: $\bar\theta_{(r,r+e_1)} = 0$, $\bar\theta_{(r,r+e_2)} = \pi r_1$ ($\bar\Theta_p = \pi$ on every plaquette). Along the sequence $L \equiv 2 \pmod 4$, the momentum grid $\frac{2\pi}{L}\mathbb{Z}^2$ avoids the four Dirac points $(\pm\frac{\pi}{2}, \pm\frac{\pi}{2})$, so the half-filled ground state $|\Phi_{\pi, L}\rangle$ of $H_F(\bar\theta)$ is unique and converges as $L \to \infty$ to the unique translation- and $SU(N)$-invariant infinite-volume $\pi$-flux ground state $\langle \cdot \rangle_0$.

**Theorem 5.** *For every even $N \ge 2$, in the static $\pi$-flux ground state $\langle \cdot \rangle_0$:*

1. *(Exact Green's function and rigorous $O(|x|^{-4})$ asymptotic)* Let $G_\pi(x) := \langle c_{0\alpha}^* c_{x\alpha}\rangle_0$ (in Landau gauge, independent of $\alpha$). Then $G_\pi(0) = \frac{1}{2}$, $G_\pi(x) = 0$ for every $x \neq 0$ with $x_1 + x_2$ even, and for every $x = (x_1, x_2) \in \mathbb{Z}^2$ with $x_1 + x_2$ odd:
   $$
   G_\pi(x) = \begin{cases}
   \dfrac{1}{2(2\pi)^2}\displaystyle\int_{[-\pi,\pi]^2} e^{i(k_1 x_1 + k_2 x_2)}\,\dfrac{\cos k_1}{\sqrt{\cos^2 k_1 + \cos^2 k_2}}\,dk_1 dk_2 & (x_1 \text{ odd},\; x_2 \text{ even}), \\[12pt]
   \dfrac{1}{2(2\pi)^2}\displaystyle\int_{[-\pi,\pi]^2} e^{i(k_1 x_1 + k_2 x_2)}\,\dfrac{\cos k_2}{\sqrt{\cos^2 k_1 + \cos^2 k_2}}\,dk_1 dk_2 & (x_1 \text{ even},\; x_2 \text{ odd}).
   \end{cases}
   $$
   Moreover, there is an absolute constant $C_R < \infty$ such that for all $x \in \mathbb{Z}^2 \setminus \{0\}$ with $x_1 + x_2$ odd,
   $$
   G_\pi(x) = \begin{cases}
   (-1)^{(x_1 - 1)/2 + x_2/2}\,\dfrac{x_1}{\pi |x|^3} + R_1(x) & (x_1 \text{ odd},\; x_2 \text{ even}), \\[10pt]
   (-1)^{x_1/2 + (x_2 - 1)/2}\,\dfrac{x_2}{\pi |x|^3} + R_2(x) & (x_1 \text{ even},\; x_2 \text{ odd}),
   \end{cases}
   \qquad |R_j(x)| \le C_R |x|^{-4}.
   $$

2. *(Exact spin correlation with exponent 4)* For every $x \neq 0$,
   $$
   C_\infty^{(0)}(x) = -\left(1 - \frac{1}{N^2}\right)|G_\pi(x)|^2.
   $$
   In particular, $|C_\infty^{(0)}(x)| \le C_1 |x|^{-4}$ for all $x \neq 0$, and for every integer $R \ge R_0$ (with $R_0$ explicit from $C_R$), choosing the axis point $x = (2\lfloor R/2\rfloor + 1, 0)$ satisfies $R \le |x| \le 2R$ and
   $$
   \max_{R \le |x| \le 2R} |C_\infty^{(0)}(x)| \;\ge\; c_1 R^{-4}, \qquad c_1 > 0.
   $$

3. *(Exact connected bond correlation with exponent 4)* For any two disjoint bonds $\{0, e_j\} \cap \{x, x+e_k\} = \emptyset$, writing $D(u, v) = \frac{1}{4N} - |g_{uv}|^2 + L(u, v) + Q(u, v)$ with $L(u, v) := -\frac{1}{N}(g_{uv} X_{vu} + g_{vu} X_{uv})$ and $Q(u, v) := -\frac{1}{2N^2}(X_{uv} X_{vu} + X_{vu} X_{uv}) - \frac{1}{N^3} X_{uu} X_{vv}$ ($X_{pq} := \sum_\alpha :c_{p\alpha}^* c_{q\alpha}:$), the linear density terms cancel identically at half filling, and
   $$
   B_{\infty,jk}^{(0)}(x) = \langle L_1 L_2\rangle_0 + \langle L_1 Q_2\rangle_0 + \langle Q_1 L_2\rangle_0 + \langle Q_1 Q_2\rangle_{0,\rm conn}
   $$
   is an exact finite polynomial in the propagators $G_\pi(x + \delta)$ ($|\delta| \le 2$) whose $O(1/N)$ and $O(1/N^3)$ terms ($\langle L_1 L_2\rangle_0$ and $\langle L_1 Q_2\rangle_0 + \langle Q_1 L_2\rangle_0$) are quadratic in the long-range propagators ($O(|x|^{-4})$) and whose $O(1/N^2)$–$O(1/N^5)$ terms ($\langle Q_1 Q_2\rangle_{0,\rm conn}$) are quartic ($O(|x|^{-8})$). Hence $|B_{\infty,jk}^{(0)}(x)| \le C_2 |x|^{-4}$ for all $x \neq 0$ and $j, k \in \{1, 2\}$.

   Consequently, the static $J = 0$ $\pi$-flux state satisfies both Conditions 1 and 2 of the PC-90840 Definition with exact exponents $a = b = 4$ for every even $N \ge 2$.

### Proof of Theorem 5

**(1)** In Landau gauge, the $2 \times 1$ unit cell (even $r_1$ and odd $r_1$) has Bloch Hamiltonian $H(k) = -2(\cos k_2\,\sigma_z + \cos k_1\,\sigma_x)$ with eigenvalues $\pm 2\sqrt{\cos^2 k_1 + \cos^2 k_2}$. The half-filled ground-state spectral projector is $P_-(k) = \frac{1}{2}\bigl(I + \frac{\cos k_2\,\sigma_z + \cos k_1\,\sigma_x}{\sqrt{\cos^2 k_1 + \cos^2 k_2}}\bigr)$, whose Fourier transform yields the stated integral for $G_\pi(x)$. Under the shift $k \mapsto k + (\pi, \pi)$, $\cos k_j \mapsto -\cos k_j$, $\sqrt{\cos^2 k_1 + \cos^2 k_2}$ is invariant, and $e^{i k\cdot x} \mapsto (-1)^{x_1 + x_2} e^{i k\cdot x}$, so $G_\pi(x) = 0$ identically whenever $x_1 + x_2$ is even and $x \neq 0$.

For the asymptotic at $x_1$ odd, $x_2$ even (the other case is identical by $x_1 \leftrightarrow x_2$), partition $[-\pi, \pi]^2$ with a smooth $C^\infty$ cutoff $\chi(q)$ supported on $|q| < \pi/4$ and equal to $1$ on $|q| \le \pi/8$ around each of the four Dirac points $K_{\sigma_1,\sigma_2} = (\sigma_1 \frac{\pi}{2}, \sigma_2 \frac{\pi}{2})$ ($\sigma_1, \sigma_2 \in \{\pm 1\}$). Away from the four Dirac points, the integrand is $C^\infty$ and periodic, so repeated integration by parts gives $O(|x|^{-M})$ for every $M \ge 1$. Near $K_{\sigma_1,\sigma_2}$, write $k = K_{\sigma_1,\sigma_2} + q$; then $e^{i k\cdot x} = \sigma_1 i (-1)^{(x_1-1)/2 + x_2/2} e^{i q\cdot x}$, $\cos k_1 = -\sigma_1 \sin q_1 = -\sigma_1 q_1 + \frac{\sigma_1}{6} q_1^3 + O(|q|^5)$, and
$$
\frac{\cos k_1}{\sqrt{\cos^2 k_1 + \cos^2 k_2}} = -\sigma_1\frac{q_1}{|q|} + \sigma_1 h_2(q) + O(|q|^4),
$$
where $h_2(q)$ is homogeneous of degree $2$ and smooth on $\mathbb{R}^2 \setminus \{0\}$. Summing over the four signs $\sigma_1, \sigma_2 \in \{\pm 1\}$, the factors $\sigma_1(-\sigma_1) = -1$ add constructively:
$$
G_\pi(x) = \frac{4}{2(2\pi)^2}(-i)(-1)^{(x_1-1)/2 + x_2/2}\int_{\mathbb{R}^2} \chi(q)\, e^{i q\cdot x}\frac{q_1}{|q|}\,d^2q + R_1(x).
$$
Using the exact 2D distributional Fourier transform $\int_{\mathbb{R}^2} e^{i q\cdot x}\frac{q_1}{|q|}\,d^2q = -i\partial_{x_1}\!\left(\frac{2\pi}{|x|}\right) = 2\pi i \frac{x_1}{|x|^3}$ gives the leading term $(-1)^{(x_1-1)/2 + x_2/2}\frac{x_1}{\pi |x|^3}$. For the remainder: the cutoff difference $(1 - \chi(q))\frac{q_1}{|q|}$ is smooth away from $0$ and decays rapidly after integration by parts ($O(|x|^{-M})$), while $\chi(q) h_2(q)$ has homogeneity $+2$ (its 3rd derivatives are locally integrable on $\mathbb{R}^2$ and its 4th derivatives are homogeneous of degree $-2$, giving $O(|x|^{-4})$ by standard Fourier-decay estimates for homogeneous symbols). Hence $|R_1(x)| \le C_R |x|^{-4}$.

**(2)** By Wick's theorem, $C_\infty^{(0)}(x) = -(1 - N^{-2})|G_\pi(x)|^2$. From (1), $|G_\pi(x)| \le (\frac{1}{\pi} + C_R)|x|^{-2}$, so $|C_\infty^{(0)}(x)| \le C_1 |x|^{-4}$. Along the axis $x = (x_1, 0)$ with $x_1 = 2\lfloor R/2\rfloor + 1$ (odd, $R \le x_1 \le R + 2 \le 2R$ for $R \ge 2$), $|G_\pi(x)| \ge \frac{1}{\pi x_1^2} - \frac{C_R}{x_1^4} \ge \frac{1}{2\pi x_1^2}$ for all $x_1 \ge \sqrt{2\pi C_R}$, yielding $|C_\infty^{(0)}(x)| \ge (1 - N^{-2})\frac{1}{4\pi^2 x_1^4} \ge (1 - N^{-2})\frac{1}{64\pi^2} R^{-4}$.

**(3)** Substituting $n_u = \frac{N}{2} + X_{uu}$ and $K_{uv} = N g_{uv} + X_{uv}$ into the symmetric Fierz identity of Theorem 1(2) gives
$$
\frac{1}{2N^2}(n_u + n_v) - \frac{1}{N^3} n_u n_v
= \frac{1}{4N} + \left(\frac{1}{2N^2} - \frac{1}{2N^2}\right)(X_{uu} + X_{vv}) - \frac{1}{N^3} X_{uu} X_{vv}
= \frac{1}{4N} - \frac{1}{N^3} X_{uu} X_{vv},
$$
so the linear density terms cancel identically and $D(u,v) = \frac{1}{4N} - |g_{uv}|^2 + L(u,v) + Q(u,v)$. For disjoint bonds $\{u, v\} \cap \{w, z\} = \emptyset$, every connected Wick contraction between $L_1 + Q_1$ and $L_2 + Q_2$ contains either $2$ crossing propagators (contributing $O(|x|^{-4})$ from $\langle L_1 L_2\rangle_0$ and $\langle L_1 Q_2\rangle_0 + \langle Q_1 L_2\rangle_0$) or $4$ crossing propagators (contributing $O(|x|^{-8})$ from $\langle Q_1 Q_2\rangle_{0,\rm conn}$). (Note that on a bipartite lattice $\langle L_1 Q_2\rangle_0$ is in general *non-zero*, e.g. $-\frac{1}{256}$ on the 4-site $\pi$-flux ring at $N=2$, because $X_{uv} X_{wz} X_{zw}$ contracts via three opposite-sublattice steps; it still contains 2 crossing propagators and decays as $O(N^{-3}|x|^{-4})$.) Thus $|B_{\infty,jk}^{(0)}(x)| \le C_2 |x|^{-4}$. $\blacksquare$

*(Verified by exact rational and $\mathbb{Q}[\sqrt{2}]$ certificates P13–P14 and negative control N10.)*

---

## 7. Theorem 6: Exact Conditional Reduction Theorem for the PC-90840 Milestone and Full Task

Using the exact sign-free Euclidean probability measure $\mu_{L,\beta,M}^{(N,J)}$ of Theorem 2, write $\mathbb{E}_{L,\beta,M}[\cdot]$ for expectation under $\mu_{L,\beta,M}^{(N,J)}$, and for each background $(\theta, A_0)$ define the background bond expectation
$$
\overline{D}_j(r; \theta, A_0) := \langle D_j(r)\rangle_{\theta, A_0} = -\left(1 - \frac{1}{N^2}\right) G_{r, r+e_j}(\theta, A_0)\, G_{r+e_j, r}(\theta, A_0) = -\left(1 - \frac{1}{N^2}\right)|G_{r, r+e_j}(\theta, A_0)|^2 \le 0.
$$

**Theorem 6 (Exact Conditional Reduction Theorem).** *Fix even $N \ge 2$, $J > 0$, and exponents $0 < b \le a < \infty$. Suppose there exist finite constants $0 < c_G \le C_G < \infty$, $C_{\rm loc} < \infty$, $C_{\rm cov} < \infty$, and an integer $R_0 \ge 1$ such that the following three uniform-in-$L$ Euclidean hypotheses hold (with $\lim_{M\to\infty}$ taken first at fixed $L, \beta$, then $\beta \to \infty$, then $L \to \infty$):*

- **(H1) Infrared upper control on dressed fermion propagators (2nd and 4th moments):**
  $$
  \limsup_{L\to\infty}\limsup_{\beta\to\infty}\limsup_{M\to\infty}\, \mathbb{E}_{L,\beta,M}\bigl[|G_{0,x}|^2\bigr] \le C_G |x|^{-b}, \qquad
  \limsup_{L\to\infty}\limsup_{\beta\to\infty}\limsup_{M\to\infty}\, \mathbb{E}_{L,\beta,M}\bigl[|G_{0,x}|^4\bigr] \le C_G^2 |x|^{-2b}
  \quad (\forall x \neq 0),
  $$
  *together with the local 4th-moment bound* $\limsup_{L\to\infty}\limsup_{\beta\to\infty}\limsup_{M\to\infty}\, \mathbb{E}_{L,\beta,M}\bigl[|G_{0,0}|^4 + |G_{0,e_j}|^4\bigr] \le C_{\rm loc}$.

- **(H2) Infrared lower control on dressed fermion propagators (absence of mass gap / confinement):**
  $$
  \liminf_{L\to\infty}\liminf_{\beta\to\infty}\liminf_{M\to\infty}\, \max_{R \le |x| \le 2R} \mathbb{E}_{L,\beta,M}\bigl[|G_{0,x}|^2\bigr] \ge c_G R^{-a}
  \quad (\forall R \ge R_0).
  $$

- **(H3) Decay of inter-background gauge-field bond covariance (absence of VBS order):**
  $$
  \limsup_{L\to\infty}\limsup_{\beta\to\infty}\limsup_{M\to\infty}\, \bigl|\operatorname{Cov}_{\mu_{L,\beta,M}}\bigl(\overline{D}_j(0),\, \overline{D}_k(x)\bigr)\bigr| \le C_{\rm cov} |x|^{-b}
  \quad (\forall x \neq 0,\; j, k \in \{1, 2\}).
  $$

*Then the ground state of $H_L$ on $\mathcal{H}_L^{\rm phys}$ at $(N, J)$ is **algebraic with exponents in $[b, a]$** in the exact sense of PC-90840.*

*In particular:*
- *Proving (H1)–(H3) with some $0 < b_N \le a_N < \infty$ on a non-empty open interval $I_N \subset (0,\infty)$ for all even $N \ge N_0$ proves the **PC-90840 Milestone**.*
- *Proving (H1)–(H3) with $[b, a] = [4-\varepsilon, 4+\varepsilon]$ on $I_N$ for all even $N \ge N_0(\varepsilon)$ proves the **full PC-90840 Task**.*

### Proof of Theorem 6

By Theorem 2, for every $L, \beta, M$ and $x \neq 0$,
$$
C_{L,\beta,M}(x) = (-1)^{x_1 + x_2}\left(1 - \frac{1}{N^2}\right) \mathbb{E}_{L,\beta,M}\bigl[|G_{0,x}|^2\bigr].
$$
Since $C_{L,\beta,M}(x) \to C_{L,\beta}(x)$ as $M \to \infty$ and $C_{L,\beta}(x) \to C_L(x)$ as $\beta \to \infty$:
- **(H1)** immediately implies $\limsup_{L\to\infty}|C_L(x)| \le (1 - N^{-2}) C_G |x|^{-b}$ for all $x \neq 0$.
- **(H2)** immediately implies $\liminf_{L\to\infty}\max_{R \le |x| \le 2R}|C_L(x)| \ge (1 - N^{-2}) c_G R^{-a}$ for all $R \ge R_0$, verifying Condition 2 of the Definition.

For the connected bond correlation $B_{L,\beta,M,jk}(x)$, for all $x$ with $|x| \le 2$ we already have the universal bound $|B_{L,jk}(x)| \le (\frac{N+1}{4N})^2 \le 2^b (\frac{N+1}{4N})^2 |x|^{-b}$ by Theorem 1(3). For $|x| \ge 3$, the bonds $\{0, e_j\}$ and $\{x, x+e_k\}$ are disjoint, and the law of total covariance under the probability measure $\mu_{L,\beta,M}^{(N,J)}$ gives the exact decomposition
$$
B_{L,\beta,M,jk}(x) = \mathbb{E}_{L,\beta,M}\bigl[B_{jk}(x; \theta, A_0)\bigr] + \operatorname{Cov}_{\mu_{L,\beta,M}}\bigl(\overline{D}_j(0),\, \overline{D}_k(x)\bigr),
$$
where $B_{jk}(x; \theta, A_0) := \langle D_j(0) D_k(x)\rangle_{\theta, A_0} - \overline{D}_j(0; \theta, A_0)\overline{D}_k(x; \theta, A_0)$ is the connected Wick bond correlation in the fixed background $(\theta, A_0)$.

In any fixed background $(\theta, A_0)$, expanding $D_j(0)$ and $D_k(x)$ via Wick's theorem produces a fixed finite sum (with $N$-uniformly bounded coefficients) of connected contractions between $\{0, e_j\}$ and $\{x, x+e_k\}$. Every connected contraction has either:
1. **Two crossing propagators** $G_{u, w} G_{z, v}$ multiplied by two local propagators $G_{\rm loc,1} G_{\rm loc,2}$ (with $u, v \in \{0, e_j\}$, $w, z \in \{x, x+e_k\}$, and each crossing distance $\ge |x| - 1 \ge \frac{2}{3}|x|$); or
2. **Four crossing propagators** $G_{u_1, w_1} G_{z_1, v_1} G_{u_2, w_2} G_{z_2, v_2}$.

By the 4-factor Hölder inequality $\mathbb{E}[|X_1 X_2 X_3 X_4|] \le \prod_{i=1}^4 (\mathbb{E}[|X_i|^4])^{1/4}$, translation invariance of $\mu_{L,\beta,M}^{(N,J)}$, and the symmetry $|G_{r,s}| = |G_{s,r}|$ (Theorem 2(2)):
- Each 2-crossing term is bounded in expectation by $C_{\rm loc}^{1/2} C_G (\frac{2}{3}|x|)^{-b}$ (in the $\limsup_{L}\limsup_{\beta}\limsup_{M}$ limit).
- Each 4-crossing term is bounded in expectation by $C_G^2 (\frac{2}{3}|x|)^{-2b} \le C_G^2 (\frac{2}{3}|x|)^{-b}$.

Combining the finite sum of intra-background Wick bounds with **(H3)** yields $\limsup_{L\to\infty}|B_{L,jk}(x)| \le C_B |x|^{-b}$ for all $x \neq 0$ and $j, k \in \{1, 2\}$, verifying Condition 1 of the Definition. $\blacksquare$

*(Verified by exact rational certificates P15–P16 and negative control N11.)*

---

## 8. Summary of the Remaining Analytical Gap

Theorem 6 reduces the entire PC-90840 problem (both Milestone and full Task) to establishing the three uniform-in-$L$ Euclidean moment bounds **(H1)**, **(H2)**, and **(H3)** for the sign-free compact $U(1)$ gauge measure $\mu_{L,\beta}^{(N,J)}$ at large even $N$ and small $J \in I_N$. Specifically:
- At $J = 0$, Theorem 5 proves (H1)–(H3) unconditionally with $a = b = 4$ (and $\operatorname{Cov}(\overline{D}_j, \overline{D}_k) = 0$).
- At $J \gg 1$, Theorem 4 shows the theory reduces to the $SU(N)$ Heisenberg antiferromagnet on $\Lambda_L$, where VBS order is expected at large $N$ (violating (H3) and/or (H2)).
- For $J > 0$ small at large even $N$, proving (H1)–(H3) requires a rigorous multiscale / renormalization-group control of the compact $U(1)$ gauge measure with massless Dirac fermions—simultaneously controlling small-field Landau-damped photon fluctuations and large-field compact $U(1)$ monopole configurations uniformly in $L \to \infty$.
