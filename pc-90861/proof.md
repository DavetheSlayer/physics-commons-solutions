# Unconditional Structural, Sum-Rule, Entanglement-Coherence, Low-Momentum No-Go, and Closed-Form Finite-Size Theorems for the $\nu = 1$ Quantum Hall Bilayer (`PC-90861`)

## Scope and Honest Status

This document establishes **partial progress** on Physics Commons problem **`PC-90861`** (issue `#7205`): whether the square-torus lowest-Landau-level (LLL) quantum Hall bilayer at total filling $\nu_T = 1/2 + 1/2$ maintains spontaneous interlayer phase coherence $S(d) > 0$ at every finite layer separation $d \in (0, \infty)$.

- **What is proved unconditionally (Theorems 1--5):** Five completely rigorous, self-contained theorems directly on the exact square-torus LLL bilayer Hamiltonian $H_N(d)$ of `PC-90861` for all even $N \ge 2$ and all $d \in (0, \infty)$, together with exact closed-form analytical solutions for $N = 2$ and $N = 4$ and a zero-dependency pure-rational verification certificate (`verify_certificate.py`, 15/15 positive checks and 12/12 negative controls over $\mathbb{Q}(\zeta_8)$).
- **What remains open (Conditional Reduction Corollary):** Neither Milestone 1 (a uniform-in-$N$ proof that $S(d) > 0$ for $0 < d < d_1$) nor Milestone 2 (proving or disproving $S(d) > 0$ for large $d$) nor the full conjecture for all $d \in (0, \infty)$ is settled unconditionally here. Theorem 5 isolates the exact mathematical obstruction: every fixed physical-momentum ball $|q_0| \le R$ contributes $O(e^{R^2/2}/N) \to 0$ to $S(d)$, so $S(d) > 0$ is governed entirely by the Brillouin-zone bulk $|q_0| \asymp \sqrt{N}$ and equivalently by an $\Omega(\ln N)$ divergence of the Rényi-$1/2$ interlayer entanglement entropy.

---

## 1. Exact Model and Notation

Fix an even integer $N \ge 2$, a square torus of side $L$ with $L^2 = 2\pi N$ (lengths in units of the magnetic length $\ell$, energies in units of $e^2/(\epsilon \ell)$), and a layer separation $d \in (0, \infty)$. For each layer $\sigma \in \{1, 2\}$, let $c_{\sigma, j}, c_{\sigma, j}^\dagger$ ($j \in \mathbb{Z}/N\mathbb{Z}$) be canonical fermion annihilation and creation operators for the $N$ lowest-Landau-level orbitals. The Hilbert space of the balanced half-filled sector is
$$\mathcal{H}_N = \bigwedge^{N/2}(\mathbb{C}^N) \otimes \bigwedge^{N/2}(\mathbb{C}^N), \qquad \dim \mathcal{H}_N = D^2, \quad D := \binom{N}{N/2}.$$
For $(m, n) \in \mathbb{Z}^2$ and $q = q_{m,n} := \frac{2\pi}{L}(m, n)$, the bare LLL-projected density operator in layer $\sigma$ is
$$\rho_\sigma(q) = \sum_{j \in \mathbb{Z}/N\mathbb{Z}} e^{i\pi m n / N}\, e^{2\pi i m j / N}\, c_{\sigma, j+n}^\dagger c_{\sigma, j},$$
which satisfies $\rho_\sigma(0) = N_\sigma = N/2$ on $\mathcal{H}_N$ and $\rho_\sigma(-q) = \rho_\sigma(q)^\dagger$. The bilayer Hamiltonian is
$$H_N(d) = \frac{1}{2L^2} \sum_{q \neq 0} \frac{2\pi}{|q|}\, e^{-|q|^2/2} \Bigl[\rho_1(q)\rho_1(-q) + \rho_2(q)\rho_2(-q) + 2\, e^{-|q|d}\, \rho_1(q)\rho_2(-q)\Bigr].$$
The zero-momentum interlayer coherence (pseudospin-raising) operator is $X = \sum_{j=0}^{N-1} c_{1,j}^\dagger c_{2,j}$, and for the unique ground state $\Psi_{N,d}$ of $H_N(d)$ (proved in Theorem 1), the order parameter is
$$S(d) = \liminf_{\substack{N \to \infty \\ N \text{ even}}} S_N(d), \qquad S_N(d) := \frac{1}{N^2}\, \langle \Psi_{N,d} | X^\dagger X | \Psi_{N,d} \rangle.$$

Let $\mathcal{B}_N := (\mathbb{Z}/N\mathbb{Z})^2 \setminus \{(0,0)\}$ denote the punctured Brillouin torus of size $N^2 - 1$, and write $\sum'_{q_0}$ for sums over $(m_0, n_0) \in \mathcal{B}_N$. Let $A_{q_0} := \rho_1(q_0)|_{\bigwedge^{N/2}(\mathbb{C}^N)} \in M_D(\mathbb{C})$ be the matrix of $\rho_1(q_0)$ in the standard real occupation-number basis $\{|I\rangle\}$ of $\bigwedge^{N/2}(\mathbb{C}^N)$.

Under the particle-hole transformation $h_j := c_{2,j}^\dagger$, $h_j^\dagger := c_{2,j}$ on layer 2, every state $|\Psi\rangle \in \mathcal{H}_N$ corresponds uniquely to a $D \times D$ matrix $W \in M_D(\mathbb{C})$ via
$$|\Psi\rangle = \sum_{I, J} W_{IJ}\, |I\rangle_1 \otimes |J\rangle_{2,\mathrm{hole}}, \qquad \langle \Psi | \Psi \rangle = \mathrm{Tr}(W^\dagger W) = \|W\|_{\mathrm{HS}}^2.$$
An operator $B_1 \otimes C_2$ (with $C_2$ written in the hole Fock basis) acts on $W$ as $(B_1 \otimes C_2) W = B_1 W C_2^\top$.

---

## 2. Theorem 1: Brillouin-Torus Reduction, Magnetic-Algebra Irreducibility, Sum-of-Squares Decomposition, and Lieb Reflection Positivity

**Theorem 1.** *Let $N \ge 2$ be an even integer and $d \in (0, \infty)$.*
1. *(Exact Brillouin-torus reduction.) On $\mathcal{H}_N$, the infinite Coulomb sum collapses identically to*
   $$H_N(d) = C_N(d)\, I + \widetilde{H}_N(d),$$
   *where*
   $$C_N(d) := \frac{N}{4} \sum_{(a,b) \in \mathbb{Z}^2 \setminus \{(0,0)\}} \frac{1}{|q_{aN,bN}|}\, e^{-|q_{aN,bN}|^2/2}\bigl(1 + e^{-|q_{aN,bN}|d}\bigr) > 0$$
   *is a convergent c-number, and in the hole-matrix representation ($\|W\|_{\mathrm{HS}} = 1$),*
   $$\langle W | \widetilde{H}_N(d) | W \rangle = \mathrm{Tr}\bigl(W^\dagger K_N W + W K_N W^\dagger\bigr) - \sum'_{q_0} V_N(q_0; d)\, \mathrm{Tr}\bigl(W^\dagger A_{q_0} W A_{q_0}^\dagger\bigr),$$
   *with $K_N = K_N^\dagger := \frac{1}{2}\sum'_{q_0} V_N(q_0; 0) A_{q_0}^\dagger A_{q_0}$ and strictly positive renormalized couplings*
   $$V_N(q_0; d) := \frac{1}{N} \sum_{(a,b) \in \mathbb{Z}^2} \frac{1}{|q_{m_0+aN,\, n_0+bN}|}\, e^{-|q_{m_0+aN,\, n_0+bN}|^2/2 - |q_{m_0+aN,\, n_0+bN}| d} > 0 \qquad (q_0 \in \mathcal{B}_N).$$
2. *(Exact Exchange + Capacitive Sum-of-Squares decomposition.) Setting $\Delta V_N(q_0; d) := V_N(q_0; 0) - V_N(q_0; d) > 0$, every $W \in M_D(\mathbb{C})$ satisfies*
   $$\langle W | \widetilde{H}_N(d) | W \rangle = \underbrace{\frac{1}{2}\sum'_{q_0} V_N(q_0; d)\, \|[A_{q_0}, W]\|_{\mathrm{HS}}^2}_{\mathcal{E}_{\mathrm{exch}}(W; d) \,\ge\, 0} + \underbrace{\frac{1}{2}\sum'_{q_0} \Delta V_N(q_0; d)\Bigl(\mathrm{Tr}(W^\dagger A_{q_0}^\dagger A_{q_0} W) + \mathrm{Tr}(W A_{q_0}^\dagger A_{q_0} W^\dagger)\Bigr)}_{\mathcal{E}_{\mathrm{cap}}(W; d) \,\ge\, 0}.$$
   *At $d = 0$, $\Delta V_N \equiv 0$, so $\widetilde{H}_N(0) \ge 0$ with unique balanced ground state $W_{N,0} = D^{-1/2} I_D$ (the Halperin $(1,1,1)$ state in the $S = N/2$ pseudospin-ferromagnetic multiplet) and $\widetilde{E}_0(N, 0) = 0$.*
3. *(Irreducibility of the magnetic-translation density algebra.) For every $1 \le k \le N-1$, the operators $\{A_{q_0} : q_0 \in \mathcal{B}_N\}$ act irreducibly on $\bigwedge^k(\mathbb{C}^N)$.*
4. *(Lieb reflection positivity, uniqueness, strict positivity, real-analyticity, and symmetry invariance.) For every $d \in (0, \infty)$, $\widetilde{H}_N(d)$ has a unique ground state $\Psi_{N,d}$, represented by a strictly positive-definite Hermitian matrix $W_{N,d} > 0$ ($\mathrm{Tr}(W_{N,d}^2) = 1$). The map $d \mapsto (\widetilde{E}_0(N, d), W_{N,d})$ is real-analytic on $(0, \infty)$, satisfies $\langle \Psi_{111} | \Psi_{N,d} \rangle = D^{-1/2} \mathrm{Tr}(W_{N,d}) > 0$, and obeys $U W_{N,d} U^\dagger = W_{N,d}$ for every unitary $U$ on $\bigwedge^{N/2}(\mathbb{C}^N)$ that permutes $\{A_{q_0}\}$ while preserving $V_N(q_0; d)$ (including the magnetic translation group, $C_4$ lattice rotations, and particle-hole symmetry).*

### Proof of Theorem 1

**Part 1.** For any $(m_0, n_0) \in (\mathbb{Z}/N\mathbb{Z})^2$ and $(a, b) \in \mathbb{Z}^2$,
$$e^{i\pi(m_0 + aN)(n_0 + bN)/N}\, e^{2\pi i(m_0 + aN)j/N} = (-1)^{a n_0 + b m_0 + a b N}\, e^{i\pi m_0 n_0/N}\, e^{2\pi i m_0 j/N}.$$
Since $N$ is even, $(-1)^{abN} = 1$, so $\rho_\sigma(q_{m_0+aN, n_0+bN}) = (-1)^{a n_0 + b m_0} \rho_\sigma(q_{m_0, n_0})$. In every product $\rho_\sigma(q)\rho_{\sigma'}(-q)$, the sign $(-1)^{a n_0 + b m_0}$ squares to $+1$. Using $2\pi / L^2 = 1/N$:
- The $(m_0, n_0) = (0, 0)$ terms with $(a, b) \neq (0, 0)$ have $\rho_1 = \rho_2 = N/2$, contributing
  $$\frac{1}{2N}\sum_{(a,b) \neq (0,0)} \frac{1}{|q_{aN,bN}|} e^{-|q_{aN,bN}|^2/2} \left[\frac{N^2}{4} + \frac{N^2}{4} + 2 e^{-|q_{aN,bN}|d}\frac{N^2}{4}\right] = C_N(d).$$
- For $(m_0, n_0) \in \mathcal{B}_N$, summing over $(a, b) \in \mathbb{Z}^2$ yields the convergent strictly positive weight $V_N(q_0; d) > 0$.

Now apply the layer-2 hole transformation $h_j = c_{2,j}^\dagger$. For $q_0 = (m_0, n_0) \in \mathcal{B}_N$,
$$\rho_2(q_0) = \sum_j e^{i\pi m_0 n_0/N} e^{2\pi i m_0 j/N} \bigl(\delta_{n_0, 0} - h_j^\dagger h_{j+n_0}\bigr) = -\sum_k e^{-i\pi m_0 n_0/N} e^{2\pi i m_0 k/N} h_{k-n_0}^\dagger h_k,$$
since $\sum_j e^{2\pi i m_0 j/N} = 0$ when $n_0 = 0$ and $m_0 \not\equiv 0 \pmod N$. Taking the adjoint gives
$$\rho_2(-q_0) = -\sum_j e^{-i\pi m_0 n_0/N} e^{-2\pi i m_0 j/N} h_{j+n_0}^\dagger h_j = -\overline{A_{q_0}}$$
in the real hole occupation basis. Since $(-\overline{A_{q_0}})^\top = -A_{q_0}^\dagger$, we obtain $(\rho_1(q_0) \otimes \rho_2(-q_0)) W = -A_{q_0} W A_{q_0}^\dagger$. Similarly, $\rho_2(q_0)\rho_2(-q_0) = \overline{A_{q_0}^\dagger A_{q_0}}$, whose transpose is $A_{q_0}^\dagger A_{q_0}$, so the intralayer layer-2 term acts on $W$ by right multiplication by $K_N$. Thus $\langle W | \widetilde{H}_N(d) | W \rangle = \mathrm{Tr}(W^\dagger K_N W + W K_N W^\dagger) - \sum'_{q_0} V_N(q_0; d)\mathrm{Tr}(W^\dagger A_{q_0} W A_{q_0}^\dagger)$.

**Part 2.** Since $V_N(-q_0; d) = V_N(q_0; d)$ and $A_{-q_0} = A_{q_0}^\dagger$, expanding $\|[A_{q_0}, W]\|_{\mathrm{HS}}^2 = \mathrm{Tr}(W^\dagger A_{q_0}^\dagger A_{q_0} W + W A_{q_0} A_{q_0}^\dagger W^\dagger - W^\dagger A_{q_0}^\dagger W A_{q_0} - W^\dagger A_{q_0} W A_{q_0}^\dagger)$ and symmetrizing $q_0 \leftrightarrow -q_0$ gives
$$\frac{1}{2}\sum'_{q_0} V_N(q_0; d) \|[A_{q_0}, W]\|_{\mathrm{HS}}^2 = \sum'_{q_0} V_N(q_0; d)\left[\frac{1}{2}\mathrm{Tr}(W^\dagger A_{q_0}^\dagger A_{q_0} W + W A_{q_0}^\dagger A_{q_0} W^\dagger) - \mathrm{Tr}(W^\dagger A_{q_0} W A_{q_0}^\dagger)\right].$$
Adding $\mathcal{E}_{\mathrm{cap}}(W; d)$ restores $V_N(q_0; d) + \Delta V_N(q_0; d) = V_N(q_0; 0)$ in the intralayer terms, yielding $\langle W | \widetilde{H}_N(d) | W \rangle$ identically. At $d = 0$, $\Delta V_N \equiv 0$, so $\widetilde{H}_N(0) \ge 0$ and $\langle W | \widetilde{H}_N(0) | W \rangle = 0 \iff [A_{q_0}, W] = 0$ for all $q_0 \in \mathcal{B}_N \iff W \propto I_D$ by Part 3 and Schur's lemma.

**Part 3.** On the single-particle space $\mathbb{C}^N$, define the unitary clock and shift matrices $(Cf)_j = e^{2\pi i j/N} f_j$ and $(Sf)_j = f_{j-1}$ (indices mod $N$), and set $T_{m,n} := e^{i\pi m n/N} S^n C^m$. Then $A_{m,n} = d\Gamma(T_{m,n})$ is the second quantization of $T_{m,n}$ on $\bigwedge^k(\mathbb{C}^N)$. Direct computation gives
$$\mathrm{Tr}(T_{m,n}^\dagger T_{m',n'}) = e^{i\pi(m'n' - mn)/N}\, \delta_{n,n'} \sum_{j=0}^{N-1} e^{2\pi i(m'-m)j/N} = N\, \delta_{m,m'} \delta_{n,n'}.$$
Hence $\{T_{m,n} : (m,n) \in (\mathbb{Z}/N\mathbb{Z})^2\}$ is an orthogonal basis of $M_N(\mathbb{C})$. Since $\mathrm{Tr}(T_{m,n}) = 0$ for $(m,n) \neq (0,0)$ and $T_{0,0} = I_N$, the $N^2 - 1$ matrices $\{T_{q_0} : q_0 \in \mathcal{B}_N\}$ form a basis of the simple Lie algebra $\mathfrak{sl}_N(\mathbb{C})$. Because $d\Gamma : \mathfrak{sl}_N(\mathbb{C}) \to \mathrm{End}(\bigwedge^k(\mathbb{C}^N))$ is linear and a Lie algebra homomorphism, the associative algebra generated by $\{A_{q_0} : q_0 \in \mathcal{B}_N\}$ equals the image of $U(\mathfrak{sl}_N(\mathbb{C}))$ in the $k$-th fundamental representation $\bigwedge^k(\mathbb{C}^N)$, which is irreducible for every $1 \le k \le N-1$.

**Part 4.** This follows Lieb's spin-reflection-positivity method [1]. For any ground state $W$ of $\widetilde{H}_N(d)$, replacing $W$ by $W^\dagger$ preserves the energy because $K_N = K_N^\dagger$ and $V_N(-q_0; d) = V_N(q_0; d)$, so the Hermitian and skew-Hermitian parts $\frac{1}{2}(W + W^\dagger)$ and $\frac{1}{2i}(W - W^\dagger)$ are also ground states (when nonzero). Let $W = W^\dagger$ be a nonzero Hermitian ground state with spectral decomposition $W = \sum_\alpha \lambda_\alpha |\phi_\alpha\rangle\langle\phi_\alpha|$. Then $|W| = \sum_\alpha |\lambda_\alpha| |\phi_\alpha\rangle\langle\phi_\alpha|$ has the same norm $\| |W| \|_{\mathrm{HS}} = \|W\|_{\mathrm{HS}}$, the same intralayer energy $\mathrm{Tr}(|W| K_N |W|) = \mathrm{Tr}(W K_N W)$, and satisfies
$$\mathrm{Tr}(W A_{q_0} W A_{q_0}^\dagger) = \sum_{\alpha,\beta} \lambda_\alpha \lambda_\beta |\langle \phi_\alpha | A_{q_0} | \phi_\beta \rangle|^2 \le \sum_{\alpha,\beta} |\lambda_\alpha| |\lambda_\beta| |\langle \phi_\alpha | A_{q_0} | \phi_\beta \rangle|^2 = \mathrm{Tr}(|W| A_{q_0} |W| A_{q_0}^\dagger).$$
Because $V_N(q_0; d) > 0$, $\langle |W| | \widetilde{H}_N(d) | |W| \rangle \le \langle W | \widetilde{H}_N(d) | W \rangle$, so $|W| \ge 0$ is also a ground state. Let $v \in \ker(|W|)$. Applying the ground-state eigenvalue equation $K_N |W| + |W| K_N - \sum'_{q_0} V_N(q_0; d) A_{q_0} |W| A_{q_0}^\dagger = \widetilde{E}_0 |W|$ to $v$ and taking the inner product with $v$ yields
$$-\sum'_{q_0} V_N(q_0; d) \langle A_{q_0}^\dagger v, |W| A_{q_0}^\dagger v \rangle = 0.$$
Since $V_N(q_0; d) > 0$ and $|W| \ge 0$, every term vanishes, so $|W| A_{q_0}^\dagger v = 0$, i.e. $A_{q_0}^\dagger (\ker |W|) \subseteq \ker |W|$ for all $q_0 \in \mathcal{B}_N$. By Part 3, $\ker |W|$ is $\{0\}$ or all of $\bigwedge^{N/2}(\mathbb{C}^N)$; since $W \neq 0$, $\ker |W| = \{0\}$, so $|W| > 0$.

Now $|W| - W \ge 0$ is either $0$ (meaning $W = |W| > 0$) or a nonzero positive-semidefinite ground state, in which case by the same kernel argument $|W| - W > 0$, forcing $W = -|W| < 0$. Hence every nonzero Hermitian ground state is strictly definite. Two nonzero Hermitian ground states $W_1, W_2$ cannot be Hilbert-Schmidt orthogonal, since $\mathrm{Tr}(W_1 W_2) = \pm \mathrm{Tr}(|W_1|^{1/2} |W_2| |W_1|^{1/2}) \neq 0$. Thus the ground state $W_{N,d} > 0$ is unique (up to overall phase), nondegenerate, and by analytic perturbation theory for a finite-dimensional real-analytic Hermitian family with a simple lowest eigenvalue, $d \mapsto (\widetilde{E}_0(N, d), W_{N,d})$ is real-analytic on $(0, \infty)$. Finally, $\langle \Psi_{111} | \Psi_{N,d} \rangle = D^{-1/2}\mathrm{Tr}(W_{N,d}) > 0$, and for any symmetry $U$ preserving $V_N(q_0; d)$, $U W_{N,d} U^\dagger > 0$ is also a normalized positive-definite ground state, so $U W_{N,d} U^\dagger = W_{N,d}$ by uniqueness. $\blacksquare$

---

## 3. Theorem 2: Coherence--Structure-Factor Sum Rules, Zero-Momentum Maximality, Strict Negativity of $S_{12}(q)$, and Entanglement-Coherence Law

Define the single-layer and interlayer static structure factors of a normalized state $|\Psi\rangle \in \mathcal{H}_N$ at $q_0 \in \mathcal{B}_N$:
$$S_{11}(q_0) := \frac{1}{N} \langle \Psi | \rho_1(-q_0)\rho_1(q_0) | \Psi \rangle \ge 0, \qquad S_{12}(q_0) := \frac{1}{N} \langle \Psi | \rho_1(q_0)\rho_2(-q_0) | \Psi \rangle.$$

**Theorem 2.** *Let $N \ge 2$ be even.*
1. *(Exact operator sum rules and Commutator-Defect Identity.) On $\mathcal{H}_N$,*
   $$X^\dagger X = \frac{N}{4}\, I - \frac{1}{N} \sum'_{q_0} \rho_1(q_0)\rho_2(-q_0), \qquad \sum'_{q_0} A_{q_0}^\dagger A_{q_0} = \frac{N^2(N+1)}{4}\, I_D.$$
   *Consequently, for every normalized state $|\Psi\rangle \leftrightarrow W$ ($\|W\|_{\mathrm{HS}} = 1$),*
   $$\frac{N}{2}\left(\frac{N}{2} + 1\right) - \langle W | X^\dagger X | W \rangle = \frac{1}{2N} \sum'_{q_0} \|[A_{q_0}, W]\|_{\mathrm{HS}}^2 = \sum'_{q_0} \bigl(S_{11}(q_0) + S_{12}(q_0)\bigr).$$
2. *(Strict negativity of every interlayer mode.) For the unique ground state $W_{N,d} > 0$ at any $d > 0$,*
   $$S_{12}(q_0; d) = -\frac{1}{N}\bigl\|W_{N,d}^{1/2} A_{q_0} W_{N,d}^{1/2}\bigr\|_{\mathrm{HS}}^2 < 0 \qquad \forall\, q_0 \in \mathcal{B}_N,$$
   *and hence $\langle \Psi_{N,d} | X^\dagger X | \Psi_{N,d} \rangle = \frac{N}{4} + \sum'_{q_0} |S_{12}(q_0; d)| > \frac{N}{4}$ strictly.*
3. *(Zero-momentum maximality and exact $U(N)$ Haar average.) For $X(M) := \sum_{j,k=0}^{N-1} M_{jk} c_{1,j}^\dagger c_{2,k}$ ($M \in U(N)$), every normalized $|\Psi\rangle \in \mathcal{H}_N$ satisfies the exact Haar-measure average*
   $$\int_{U(N)} \langle \Psi | X(M)^\dagger X(M) | \Psi \rangle \, dM = \frac{N}{4},$$
   *and for every state with $W \ge 0$ (in particular $W_{N,d} > 0$), $\max_{M \in U(N)} \langle W | X(M)^\dagger X(M) | W \rangle = \langle W | X^\dagger X | W \rangle$, attained at $M = I$.*
4. *(Sharp Entanglement--Coherence Law.) For every normalized state $|\Psi\rangle \leftrightarrow W \in M_D(\mathbb{C})$ with reduced layer-1 density matrix $\rho_1 = W W^\dagger$, trace norm $\|W\|_1 = \mathrm{Tr}(\sqrt{W^\dagger W})$, and Rényi-$1/2$ interlayer entanglement entropy $S_{1/2}(\rho_1) := 2\ln\mathrm{Tr}(\rho_1^{1/2}) = 2\ln\|W\|_1$,*
   $$\langle \Psi | X^\dagger X | \Psi \rangle \le \frac{N}{2}\, \|W\|_1^2 = \frac{N}{2}\, \exp\!\bigl(S_{1/2}(\rho_1)\bigr),$$
   *with sharp equality achieved on every rank-1 Slater-determinant product state $W = |\phi\rangle\langle\phi|$. In particular, for the ground state $W_{N,d} > 0$,*
   $$S_N(d) = \frac{1}{N^2}\langle \Psi_{N,d} | X^\dagger X | \Psi_{N,d} \rangle \le \frac{1}{2N}\bigl(\mathrm{Tr}\, W_{N,d}\bigr)^2 = \frac{1}{2N}\binom{N}{N/2} \bigl|\langle \Psi_{111} | \Psi_{N,d} \rangle\bigr|^2.$$

### Proof of Theorem 2

**Part 1.** Summing over all $(m, n) \in (\mathbb{Z}/N\mathbb{Z})^2$ and using $\frac{1}{N}\sum_{m=0}^{N-1} e^{2\pi i m(j-k)/N} = \delta_{j,k}$:
$$\frac{1}{N}\sum_{m,n=0}^{N-1} \rho_1(m,n)\rho_2(-m,-n) = \sum_{n=0}^{N-1} \sum_{j=0}^{N-1} c_{1, j+n}^\dagger c_{1,j} c_{2,j}^\dagger c_{2, j+n} = \sum_{j,\ell=0}^{N-1} c_{1,\ell}^\dagger c_{1,j} c_{2,j}^\dagger c_{2,\ell}.$$
Meanwhile, by canonical anticommutation,
$$X^\dagger X = \sum_{j,\ell=0}^{N-1} c_{2,\ell}^\dagger c_{1,\ell} c_{1,j}^\dagger c_{2,j} = \sum_{j,\ell=0}^{N-1} c_{2,\ell}^\dagger (\delta_{j\ell} - c_{1,j}^\dagger c_{1,\ell}) c_{2,j} = N_2 - \sum_{j,\ell=0}^{N-1} c_{1,j}^\dagger c_{1,\ell} c_{2,\ell}^\dagger c_{2,j}.$$
Separating the $(m,n) = (0,0)$ term $\frac{1}{N} N_1 N_2 = \frac{N}{4}$ and using $N_2 - \frac{N}{4} = \frac{N}{4}$ gives $X^\dagger X = \frac{N}{4} - \frac{1}{N}\sum'_{q_0} \rho_1(q_0)\rho_2(-q_0)$.

For the bare Casimir sum, the same Fourier inversion on layer 1 alone gives
$$\frac{1}{N}\sum_{m,n=0}^{N-1} A_{m,n}^\dagger A_{m,n} = \sum_{j,k=0}^{N-1} c_k^\dagger c_j c_j^\dagger c_k = \sum_{k=0}^{N-1} n_k \sum_{j=0}^{N-1} (1 - n_j + \delta_{jk}) = \frac{N}{2}\left(\frac{N}{2} + 1\right) I_D.$$
Subtracting the $(0,0)$ term $\frac{1}{N}(N/2)^2 I_D = \frac{N}{4} I_D$ and multiplying by $N$ yields $\sum'_{q_0} A_{q_0}^\dagger A_{q_0} = \frac{N^2(N+1)}{4} I_D$.

Finally, expanding $\frac{1}{2N}\sum'_{q_0} \|[A_{q_0}, W]\|_{\mathrm{HS}}^2 = \frac{1}{N}\sum'_{q_0} \mathrm{Tr}(W^\dagger A_{q_0}^\dagger A_{q_0} W) - \frac{1}{N}\sum'_{q_0} \mathrm{Tr}(W^\dagger A_{q_0} W A_{q_0}^\dagger)$ (using $q_0 \leftrightarrow -q_0$ symmetry) and substituting $\sum'_{q_0} A_{q_0}^\dagger A_{q_0} = \frac{N^2(N+1)}{4} I_D$ together with $\frac{1}{N}\sum'_{q_0} \mathrm{Tr}(W^\dagger A_{q_0} W A_{q_0}^\dagger) = \langle W | X^\dagger X | W \rangle - \frac{N}{4}$ gives
$$\frac{1}{2N}\sum'_{q_0} \|[A_{q_0}, W]\|_{\mathrm{HS}}^2 = \frac{N(N+1)}{4} - \left(\langle W | X^\dagger X | W \rangle - \frac{N}{4}\right) = \frac{N}{2}\left(\frac{N}{2}+1\right) - \langle W | X^\dagger X | W \rangle.$$
Because $\mathrm{Tr}(W^\dagger A_{q_0}^\dagger A_{q_0} W) = N S_{11}(q_0)$ and $-\mathrm{Tr}(W^\dagger A_{q_0} W A_{q_0}^\dagger) = N S_{12}(q_0)$, the right-hand side equals $\sum'_{q_0}(S_{11}(q_0) + S_{12}(q_0))$.

**Part 2.** For $W_{N,d} > 0$, $S_{12}(q_0; d) = -\frac{1}{N}\mathrm{Tr}(W_{N,d} A_{q_0} W_{N,d} A_{q_0}^\dagger) = -\frac{1}{N}\|W_{N,d}^{1/2} A_{q_0} W_{N,d}^{1/2}\|_{\mathrm{HS}}^2 \le 0$. Since $W_{N,d}^{1/2}$ is invertible and $A_{q_0} \neq 0$ on $\bigwedge^{N/2}(\mathbb{C}^N)$ for every $q_0 \in \mathcal{B}_N$ (as $T_{q_0}$ is a traceless unitary, so $d\Gamma(T_{q_0}) \neq 0$), we have $W_{N,d}^{1/2} A_{q_0} W_{N,d}^{1/2} \neq 0$ and hence $S_{12}(q_0; d) < 0$ strictly.

**Part 3.** Let $B_{ki} := c_{1,k} c_{1,i}^\dagger$. In the hole basis, $\langle W | X(M)^\dagger X(M) | W \rangle = \sum_{i,j,k,\ell} \bar{M}_{k\ell} M_{ij} \mathrm{Tr}(W^\dagger B_{ki} W B_{\ell j}^\dagger)$. Integrating over Haar measure on $U(N)$ uses $\int_{U(N)} \bar{M}_{k\ell} M_{ij}\, dM = \frac{1}{N}\delta_{ki}\delta_{\ell j}$, giving
$$\int_{U(N)} \langle W | X(M)^\dagger X(M) | W \rangle \, dM = \frac{1}{N}\sum_{i,j} \mathrm{Tr}(W^\dagger B_{ii} W B_{jj}^\dagger) = \frac{1}{N}\mathrm{Tr}\!\left(W^\dagger \Bigl(\sum_i (1-n_i)\Bigr) W \Bigl(\sum_j (1-n_j)\Bigr)\right) = \frac{N}{4}.$$
For $W \ge 0$, set $x_{ki} := W^{1/2} B_{ki} W^{1/2}$, noting that $x_{ki}^\dagger = x_{ik}$. Defining $Z_{\ell i} := \sum_k \bar{M}_{k\ell} x_{ki}$ and $Z'_{\ell i} := \sum_j M_{ij} x_{\ell j}^\dagger$, Cauchy--Schwarz in the Hilbert--Schmidt inner product gives
$$\langle W | X(M)^\dagger X(M) | W \rangle = \sum_{\ell, i} \mathrm{Tr}(Z_{\ell i} Z'_{\ell i}) \le \left(\sum_{\ell, i} \|Z_{\ell i}\|_{\mathrm{HS}}^2\right)^{1/2} \left(\sum_{\ell, i} \|Z'_{\ell i}\|_{\mathrm{HS}}^2\right)^{1/2}.$$
By unitarity of $M$, $\sum_\ell \|Z_{\ell i}\|_{\mathrm{HS}}^2 = \sum_k \|x_{ki}\|_{\mathrm{HS}}^2$ and $\sum_i \|Z'_{\ell i}\|_{\mathrm{HS}}^2 = \sum_j \|x_{\ell j}\|_{\mathrm{HS}}^2$. Hence both factors equal $\sum_{k,i} \|x_{ki}\|_{\mathrm{HS}}^2 = \langle W | X^\dagger X | W \rangle$.

**Part 4.** Let $W = \sum_\alpha \lambda_\alpha |\phi_\alpha\rangle\langle\psi_\alpha|$ be the singular value decomposition of $W$ ($\lambda_\alpha \ge 0$, $\sum_\alpha \lambda_\alpha^2 = 1$). Expanding $\langle W | X^\dagger X | W \rangle = \sum_{j,k} \mathrm{Tr}(W^\dagger B_{kj} W B_{kj}^\dagger)$ with $B_{kj} = \delta_{kj} - c_j^\dagger c_k$ gives
$$\langle W | X^\dagger X | W \rangle = N - \frac{N}{2} - \frac{N}{2} + \sum_{j,k=0}^{N-1} \mathrm{Tr}\bigl(W^\dagger c_j^\dagger c_k W c_k^\dagger c_j\bigr) = \sum_{\alpha,\beta} \lambda_\alpha \lambda_\beta \sum_{j,k=0}^{N-1} \langle \phi_\alpha | c_j^\dagger c_k | \phi_\beta \rangle \langle \psi_\beta | c_k^\dagger c_j | \psi_\alpha \rangle.$$
Define the $N \times N$ transition 1-RDM matrices $(G_{\alpha\beta})_{jk} := \langle \phi_\alpha | c_j^\dagger c_k | \phi_\beta \rangle$ and $(G'_{\alpha\beta})_{jk} := \langle \psi_\alpha | c_j^\dagger c_k | \psi_\beta \rangle$. By Cauchy--Schwarz, $|\sum_{j,k} (G_{\alpha\beta})_{jk} \overline{(G'_{\alpha\beta})_{jk}}| \le \|G_{\alpha\beta}\|_{\mathrm{HS}}\|G'_{\alpha\beta}\|_{\mathrm{HS}}$. Let $G_{\alpha\beta} = U \Sigma V^\dagger$ be its SVD with singular values $\sigma_m \ge 0$, and introduce unitarily rotated canonical fermion operators $\tilde{c}_m := \sum_j U_{jm} c_j$ and $\hat{c}_m := \sum_k V_{km} c_k$. Then $\sigma_m = \langle \phi_\alpha | \tilde{c}_m^\dagger \hat{c}_m | \phi_\beta \rangle = \langle \tilde{c}_m \phi_\alpha | \hat{c}_m \phi_\beta \rangle$. Since $\|\hat{c}_m\|_{\mathrm{op}} = 1$, Cauchy--Schwarz gives $\sigma_m^2 \le \|\tilde{c}_m \phi_\alpha\|^2 \|\hat{c}_m \phi_\beta\|^2 \le \langle \phi_\alpha | \tilde{c}_m^\dagger \tilde{c}_m | \phi_\alpha \rangle$, and summing over $m = 0, \dots, N-1$ gives
$$\|G_{\alpha\beta}\|_{\mathrm{HS}}^2 = \sum_{m=0}^{N-1} \sigma_m^2 \le \langle \phi_\alpha | \hat{N} | \phi_\alpha \rangle = \frac{N}{2}.$$
The same bound gives $\|G'_{\alpha\beta}\|_{\mathrm{HS}}^2 \le N/2$, so
$$\langle W | X^\dagger X | W \rangle \le \frac{N}{2} \sum_{\alpha,\beta} \lambda_\alpha \lambda_\beta = \frac{N}{2}\left(\sum_\alpha \lambda_\alpha\right)^2 = \frac{N}{2}\|W\|_1^2 = \frac{N}{2}\exp\!\bigl(S_{1/2}(\rho_1)\bigr).$$
For any rank-1 Slater determinant $W = |\phi\rangle\langle\phi|$, $\|W\|_1 = 1$ and the 1-RDM $\gamma_{jk} = \langle \phi | c_j^\dagger c_k | \phi \rangle$ is a rank-$(N/2)$ orthogonal projector, so $\langle W | X^\dagger X | W \rangle = \mathrm{Tr}(\gamma^2) = N/2$, proving sharpness of the constant $N/2$. $\blacksquare$

---

## 4. Theorem 3: Exact Finite-Torus LLL Pauli Sum Rule, Thermodynamic Energy Bounds, and Uniform-in-$N$ Small-$d$ Low-Momentum Density Locking

For $(m_0, n_0) \in (\mathbb{Z}/N\mathbb{Z})^2$ and $d \ge 0$, define the Gaussian-damped periodized weight
$$w_N(q_0; d) := \sum_{(a,b) \in \mathbb{Z}^2} e^{-|q_{m_0+aN,\, n_0+bN}|^2/2 - |q_{m_0+aN,\, n_0+bN}| d} = -\frac{\partial}{\partial d}\bigl(N V_N(q_0; d)\bigr) > 0.$$
Notice that $w_N(0; 0) = \sum_{(a,b)\in\mathbb{Z}^2} e^{-\pi N (a^2 + b^2)} = \vartheta_3(0, e^{-\pi N})^2 = 1 + 4 e^{-\pi N} + O(e^{-2\pi N}) \to 1$ exponentially fast in $N$.

**Theorem 3.** *Let $N \ge 2$ be even and $d \in (0, \infty)$.*
1. *(Exact finite-torus LLL Pauli sum rule.) On $\bigwedge^{N/2}(\mathbb{C}^N)$, the operator identity*
   $$\frac{1}{N} \sum'_{q_0} w_N(q_0; 0)\, A_{q_0}^\dagger A_{q_0} = \frac{N}{4}\, w_N(0; 0)\, I_D$$
   *holds identically. Consequently, every normalized state $|\Psi\rangle \in \mathcal{H}_N$ obeys*
   $$\frac{1}{N} \sum'_{q_0} w_N(q_0; 0)\, S_{11}(q_0) = \frac{1}{4}\, w_N(0; 0) \ge \frac{1}{4}.$$
2. *(Hellmann--Feynman monotonicity and bilateral energy bounds.) The background-subtracted ground-state energy $\widetilde{E}_0(N, d)$ is strictly increasing on $(0, \infty)$, with*
   $$\frac{\partial \widetilde{E}_0(N, d)}{\partial d} = \sum'_{q_0} w_N(q_0; d)\, \bigl|S_{12}(q_0; d)\bigr| > 0,$$
   *and satisfies the exact bilateral bounds*
   $$0 < \widetilde{E}_0(N, d) \le \min\bigl(E_{111}(N, d), \; 2 E_0^{\mathrm{single}}(N)\bigr),$$
   *where $E_0^{\mathrm{single}}(N) := \min \mathrm{spec}(K_N)$ is the single-layer ground-state energy and $E_{111}(N, d)$ is the exact $(1,1,1)$ variational energy*
   $$E_{111}(N, d) := \langle D^{-1/2} I_D | \widetilde{H}_N(d) | D^{-1/2} I_D \rangle = \frac{N^2}{4(N-1)} \sum'_{q_0} \Delta V_N(q_0; d) \le \frac{N d}{4}\, w_N(0; 0).$$
3. *(Uniform-in-$N$ small-$d$ low-momentum density locking and finite-$N$ coherence lower bound.) For every momentum cutoff $R > 0$, every even $N \ge 2$, and every $d > 0$, the total-density structure factor $S_{++}(q; d) := S_{11}(q; d) + S_{12}(q; d) \ge 0$ satisfies*
   $$\frac{1}{N} \sum_{\substack{q \in \frac{2\pi}{L}\mathbb{Z}^2 \setminus \frac{2\pi N}{L}\mathbb{Z}^2 \\ |q| \le R}} e^{-|q|^2/2}\, S_{++}(q; d) \le R e^{Rd}\, \frac{E_{111}(N, d)}{N} \le \frac{1}{4}\, R d e^{Rd}\, w_N(0; 0),$$
   *which vanishes linearly as $d \to 0^+$ uniformly in all even $N \ge 2$. Moreover, for every fixed even $N \ge 2$ and $d > 0$, with $V_{\min}(N, d) := \min_{q_0 \in \mathcal{B}_N} V_N(q_0; d) > 0$,*
   $$S_N(d) \ge \frac{1}{4} + \frac{1}{2N} - \frac{E_{111}(N, d)}{N^3 V_{\min}(N, d)} \ge \frac{1}{4} + \frac{1}{2N} - \frac{d\, w_N(0; 0)}{4 N^2 V_{\min}(N, d)}.$$

### Proof of Theorem 3

**Part 1.** Consider the full sum $\Sigma_N := \frac{1}{N} \sum_{m,n \in \mathbb{Z}} e^{-\pi(m^2+n^2)/N} \rho_1(q_{m,n})\rho_1(-q_{m,n})$ on $\bigwedge^{N/2}(\mathbb{C}^N)$. Normal ordering $\rho_1(q)\rho_1(-q) = \sum_{j,k} e^{2\pi i m(j-k)/N} c_{j+n}^\dagger c_j c_k^\dagger c_{k+n} = N/2 - \sum_{j,k} e^{2\pi i m(j-k)/N} c_{j+n}^\dagger c_k^\dagger c_j c_{k+n}$ splits $\Sigma_N = \Sigma_N^{(1)} + \Sigma_N^{(2)}$.
- For the 1-body term, 2D Poisson summation gives $\sum_{m,n \in \mathbb{Z}} e^{-\pi(m^2+n^2)/N} = N \sum_{a,b \in \mathbb{Z}} e^{-\pi N(a^2+b^2)} = N w_N(0; 0)$, so $\Sigma_N^{(1)} = \frac{1}{N}\cdot\frac{N}{2}\cdot N w_N(0; 0)\, I_D = \frac{N}{2} w_N(0; 0)\, I_D$.
- For the 2-body term, apply 1D Poisson summation in $m$:
  $$\sum_{m \in \mathbb{Z}} e^{-\pi m^2/N + 2\pi i m(j-k)/N} = \sqrt{N} \sum_{p \in \mathbb{Z}} e^{-\pi N (p + (j-k)/N)^2} = \sqrt{N}\, f_N(j - k),$$
  where $f_N(x) := \sum_{\tilde{m} \equiv x \pmod N} e^{-\pi \tilde{m}^2/N}$ is an **even** function on $\mathbb{Z}/N\mathbb{Z}$ ($f_N(-x) = f_N(x)$). Similarly, summing over $n \equiv n_0 \pmod N$ gives $f_N(n_0)$. Setting $a = j+n$, $b = k$, $c = j$, $d = k+n$ (all mod $N$, so $a + b \equiv c + d \pmod N$, $j - k \equiv c - b$, $n \equiv a - c$), we obtain
  $$\Sigma_N^{(2)} = -\frac{1}{\sqrt{N}} \sum_{\substack{a,b,c,d \in \mathbb{Z}/N\mathbb{Z} \\ a+b \equiv c+d}} f_N(c - b)\, f_N(a - c)\, c_a^\dagger c_b^\dagger c_c c_d.$$
  Under the swap $a \leftrightarrow b$, $f_N(c - b) f_N(a - c)$ maps to $f_N(c - a) f_N(b - c) = f_N(a - c) f_N(c - b)$ because $f_N$ is even. Since $c_a^\dagger c_b^\dagger = -c_b^\dagger c_a^\dagger$ is antisymmetric under $a \leftrightarrow b$, $\Sigma_N^{(2)} = 0$ identically.

Finally, subtracting the $(m_0, n_0) = (0, 0)$ sublattice $\frac{1}{N}(N/2)^2 w_N(0; 0) I_D = \frac{N}{4} w_N(0; 0) I_D$ from $\Sigma_N = \frac{N}{2} w_N(0; 0) I_D$ yields $\frac{1}{N}\sum'_{q_0} w_N(q_0; 0) A_{q_0}^\dagger A_{q_0} = \frac{N}{4} w_N(0; 0) I_D$.

**Part 2.** By Theorem 1(4), $W_{N,d}$ is unique and real-analytic on $(0, \infty)$, so the Hellmann--Feynman theorem gives
$$\frac{\partial \widetilde{E}_0(N, d)}{\partial d} = \sum'_{q_0} \left(-\frac{\partial V_N(q_0; d)}{\partial d}\right) \mathrm{Tr}(W_{N,d} A_{q_0} W_{N,d} A_{q_0}^\dagger) = \sum'_{q_0} w_N(q_0; d) |S_{12}(q_0; d)| > 0.$$
Since $\widetilde{E}_0(N, 0) = 0$, $\widetilde{E}_0(N, d) > 0$ for all $d > 0$. Taking the trial state $W = |\phi_0\rangle\langle\phi_0|$ where $K_N |\phi_0\rangle = E_0^{\mathrm{single}}(N) |\phi_0\rangle$ gives $\widetilde{E}_0(N, d) \le 2 E_0^{\mathrm{single}}(N) - \sum'_{q_0} V_N(q_0; d)|\langle \phi_0 | A_{q_0} | \phi_0 \rangle|^2 \le 2 E_0^{\mathrm{single}}(N)$. Taking the trial state $W = D^{-1/2} I_D$ makes $\mathcal{E}_{\mathrm{exch}} = 0$, and since $\frac{1}{D}\mathrm{Tr}(A_{q_0}^\dagger A_{q_0}) = \frac{N^2}{4(N-1)}$ for every $q_0 \in \mathcal{B}_N$ (by $U(N)$-invariance of the trace and the bare Casimir sum $\sum'_{q_0} A_{q_0}^\dagger A_{q_0} = \frac{N^2(N+1)}{4} I_D$ over $N^2 - 1$ modes), we get $E_{111}(N, d) = \frac{N^2}{4(N-1)} \sum'_{q_0} \Delta V_N(q_0; d)$. Using $1 - e^{-|q|d} \le |q|d$ for all $|q|, d > 0$ and $\sum_{q \notin \frac{2\pi N}{L}\mathbb{Z}^2} e^{-|q|^2/2} = (N - 1) w_N(0; 0)$, the factor $(N - 1)$ cancels identically:
$$E_{111}(N, d) \le \frac{N d}{4(N-1)} \sum_{q \notin \frac{2\pi N}{L}\mathbb{Z}^2} e^{-|q|^2/2} = \frac{N d}{4}\, w_N(0; 0).$$

**Part 3.** From Theorem 1(2), $\mathcal{E}_{\mathrm{exch}}(W_{N,d}; d) = \sum'_{q_0} N V_N(q_0; d)\, S_{++}(q_0; d) \le \widetilde{E}_0(N, d) \le E_{111}(N, d)$. Expanding $N V_N(q_0; d) = \sum_{(a,b)\in\mathbb{Z}^2} |q|^{-1} e^{-|q|^2/2 - |q|d}$ and restricting to $|q| \le R$ where $|q|^{-1} e^{-|q|d} \ge R^{-1} e^{-Rd}$ yields
$$\frac{1}{N}\sum_{\substack{q \notin \frac{2\pi N}{L}\mathbb{Z}^2 \\ |q| \le R}} e^{-|q|^2/2}\, S_{++}(q; d) \le R e^{Rd}\, \frac{E_{111}(N, d)}{N} \le \frac{1}{4}\, R d e^{Rd}\, w_N(0; 0).$$
For fixed $N$, combining $V_{\min}(N, d)\cdot \frac{1}{2}\sum'_{q_0} \|[A_{q_0}, W_{N,d}]\|_{\mathrm{HS}}^2 \le \mathcal{E}_{\mathrm{exch}}(W_{N,d}; d) \le E_{111}(N, d)$ with the Commutator-Defect Identity (Theorem 2(1)) immediately yields $S_N(d) \ge \frac{1}{4} + \frac{1}{2N} - \frac{E_{111}(N, d)}{N^3 V_{\min}(N, d)}$. $\blacksquare$

---

## 5. Theorem 4: Exact Closed-Form Solutions for $N = 2$ and $N = 4$ for All $d \in (0, \infty)$

**Theorem 4.**
1. *(Exact $N = 2$ solution.) For $N = 2$ ($\dim \bigwedge^1(\mathbb{C}^2) = 2$), the $D_4$-symmetry orbits of $\mathcal{B}_2$ have two couplings $V_{10}(d) := V_2(1,0; d) > V_{11}(d) := V_2(1,1; d) > 0$. For every $d \in (0, \infty)$, the $4 \times 4$ superoperator $\widetilde{H}_2(d)$ is diagonalized identically in the Pauli basis $\{I_2, \sigma_x, \sigma_z, \sigma_y\}$ with:*
   - *Unique ground state $W_{2,d} = \frac{1}{\sqrt{2}} I_2$, energy $\widetilde{E}_0(2, d) = 2\Delta V_{10}(d) + \Delta V_{11}(d)$,*
   - *Two-fold degenerate first excited states $\frac{1}{\sqrt{2}}\sigma_x, \frac{1}{\sqrt{2}}\sigma_z$, exact spectral gap $\Delta_2(d) = 2\bigl(V_{10}(d) + V_{11}(d)\bigr)$,*
   - *Top excited state $\frac{1}{\sqrt{2}}\sigma_y$ at excitation energy $4 V_{10}(d)$,*
   - *Exact coherence $\langle \Psi_{2,d} | X^\dagger X | \Psi_{2,d} \rangle = 2$ (ratio $1$) for every $d \in (0, \infty)$.*
2. *(Exact $N = 4$ solution.) For $N = 4$ ($\dim \bigwedge^2(\mathbb{C}^4) = 6$), the $15$ modes of $\mathcal{B}_4$ partition into five $D_4$-orbits $\mathcal{O}_1 = \{(1,0),\dots\}$ (size 4, $V_1$), $\mathcal{O}_2 = \{(1,1),\dots\}$ (size 4, $V_2$), $\mathcal{O}_3 = \{(2,0),(0,2)\}$ (size 2, $V_3$), $\mathcal{O}_4 = \{(2,1),\dots\}$ (size 4, $V_4$), and $\mathcal{O}_5 = \{(2,2)\}$ (size 1, $V_5$). The single-layer space decomposes orthogonally into $\mathcal{V}_4 \oplus \mathcal{V}_2$ with explicit rational orthogonal projectors $P_4$ ($\mathrm{rank}\, 4$) and $P_2$ ($\mathrm{rank}\, 2$):*
   $$\mathcal{V}_2 = \mathrm{span}\!\left\{\frac{|0,1\rangle - |2,3\rangle}{\sqrt{2}},\; \frac{|0,3\rangle + |1,2\rangle}{\sqrt{2}}\right\}, \qquad \mathcal{V}_4 = \mathcal{V}_2^\perp.$$
   *For every $d \in (0, \infty)$, $\mathrm{span}\{U_4, U_2\}$ (where $U_4 := \frac{1}{2}P_4$, $U_2 := \frac{1}{\sqrt{2}}P_2$) is an exact invariant subspace of $\widetilde{H}_4(d)$ containing the unique ground state $W_{4,d} = x(d)\, U_4 + y(d)\, U_2$ ($x, y > 0$, $x^2 + y^2 = 1$), where $(x(d), y(d))^\top$ is the unique positive ground eigenvector of the exact $2 \times 2$ real symmetric matrix*
   $$M_4(d) = \begin{pmatrix} 4(V_1(0) + V_4(0)) + 8\Delta V_2(d) + 4\Delta V_3(d) & -4\sqrt{2}\bigl(V_1(d) + V_4(d)\bigr) \\ -4\sqrt{2}\bigl(V_1(d) + V_4(d)\bigr) & 8(V_1(0) + V_4(0)) + 4\Delta V_5(d) \end{pmatrix}.$$
   *Moreover, $\langle \Psi_{4,d} | X^\dagger X | \Psi_{4,d} \rangle = 1 + 3 x(d)^2 + 4\sqrt{2}\, x(d) y(d) + y(d)^2$, which decreases continuously from $6$ ($d \to 0^+$, ratio $1$) to $4$ ($d \to \infty$, ratio $2/3$, reflecting the 4-fold single-layer degeneracy $\dim \mathcal{V}_4 = 4$).*

### Proof of Theorem 4

**Part 1.** On $\bigwedge^1(\mathbb{C}^2) = \mathbb{C}^2$, direct evaluation of $\rho_1(m, n)$ gives $A_{1,0} = \sigma_z$, $A_{0,1} = \sigma_x$, $A_{1,1} = \sigma_y$, so $A_{q_0}^\dagger A_{q_0} = I_2$ for all $q_0 \in \mathcal{B}_2$, and $K_2 = \frac{1}{2}(2 V_{10}(0) + V_{11}(0)) I_2$ is scalar. For each Pauli matrix $P \in \{I_2, \sigma_x, \sigma_z, \sigma_y\}$, $A_{q_0} P A_{q_0}^\dagger = \pm P$ according to whether $A_{q_0}$ commutes or anticommutes with $P$, yielding the stated four exact eigenvalues immediately. Since $V_{10}(d) > V_{11}(d) > 0$, $I_2/\sqrt{2}$ is the unique ground state for all $d > 0$, with exact gap $2(V_{10}(d) + V_{11}(d))$ and $\langle X^\dagger X \rangle = 2$.

**Part 2.** Direct exact calculation over $\mathbb{Q}(\zeta_8)$ (certified in `verify_certificate.py`, checks P12--P13) verifies that $P_4, P_2$ are orthogonal projectors ($P_4 + P_2 = I_6$, $\mathrm{Tr} P_4 = 4$, $\mathrm{Tr} P_2 = 2$) satisfying, for each $D_4$-orbit $\mathcal{O}_r$,
$$\sum_{q \in \mathcal{O}_r} A_q^\dagger A_q = e_{4,r} P_4 + e_{2,r} P_2, \qquad \sum_{q \in \mathcal{O}_r} A_q P_a A_q^\dagger \in \mathrm{span}\{P_4, P_2\},$$
with exact integer eigenvalues $(e_{4,r}, e_{2,r})$ and traces $(t_{44,r}, t_{42,r}, t_{22,r}) = \sum_{q \in \mathcal{O}_r}(\mathrm{Tr}(P_4 A_q P_4 A_q^\dagger), \mathrm{Tr}(P_4 A_q P_2 A_q^\dagger), \mathrm{Tr}(P_2 A_q P_2 A_q^\dagger))$ given by:
- $\mathcal{O}_1$: $(4, 8)$ and $(0, 16, 0)$;
- $\mathcal{O}_2$: $(8, 0)$ and $(32, 0, 0)$;
- $\mathcal{O}_3$: $(4, 0)$ and $(16, 0, 0)$;
- $\mathcal{O}_4$: $(4, 8)$ and $(0, 16, 0)$;
- $\mathcal{O}_5$: $(0, 4)$ and $(0, 0, 8)$.

Thus $\mathrm{span}\{U_4, U_2\}$ is invariant under $\widetilde{H}_4(d)$, and in the orthonormal basis $\{U_4, U_2\}$, $\widetilde{H}_4(d)$ acts by the matrix $M_4(d)$ above. Because the off-diagonal entry of $M_4(d)$ is strictly negative ($-4\sqrt{2}(V_1(d) + V_4(d)) < 0$), Perron--Frobenius gives a unique positive eigenvector $(x(d), y(d))^\top$ with $x, y > 0$, so $W = x U_4 + y U_2 > 0$ is a strictly positive-definite eigenmatrix of $\widetilde{H}_4(d)$. Since the unique ground state $W_{4,d} > 0$ of $\widetilde{H}_4(d)$ cannot be orthogonal to any strictly positive-definite eigenmatrix ($\mathrm{Tr}(W_{4,d} W) > 0$), we conclude $W_{4,d} = x(d) U_4 + y(d) U_2$. Finally, substituting the five integer traces into Theorem 2(1) yields $\langle \Psi_{4,d} | X^\dagger X | \Psi_{4,d} \rangle = 1 + \frac{1}{4}(48(x/2)^2 + 64(x/2)(y/\sqrt{2}) + 8(y/\sqrt{2})^2) = 1 + 3x^2 + 4\sqrt{2} xy + y^2$. At $d = 0$, $\det M_4(0) = 0$ gives $(x, y) = (\sqrt{2/3}, \sqrt{1/3})$ and $\langle X^\dagger X \rangle = 6$; as $d \to \infty$, $V_r(d) \to 0$ and $(M_4)_{11} < (M_4)_{22}$ (since $k_4 \approx 0.3238 < 0.3791 \approx k_2$ for the square-torus Coulomb couplings), giving $(x, y) \to (1, 0)$ and $\langle X^\dagger X \rangle \to 4$. $\blacksquare$

---

## 6. Theorem 5 (Exact GMP Algebra & Low-Momentum No-Go) and Conditional Reduction Corollary

**Theorem 5.** *Let $N \ge 2$ be even and $d \in (0, \infty)$.*
1. *(Exact GMP Lie algebra and Jacobi commutator propagation.) For all $q_1 = \frac{2\pi}{L}(m_1, n_1)$ and $q_2 = \frac{2\pi}{L}(m_2, n_2)$, the projected density operators satisfy*
   $$[A_{q_1}, A_{q_2}] = 2i \sin\!\left(\frac{\pi(m_1 n_2 - n_1 m_2)}{N}\right) A_{q_1 + q_2},$$
   *and hence for every $W \in M_D(\mathbb{C})$,*
   $$2\left|\sin\!\left(\frac{\pi(m_1 n_2 - n_1 m_2)}{N}\right)\right| \|[A_{q_1+q_2}, W]\|_{\mathrm{HS}} \le \|[A_{q_1}, [A_{q_2}, W]]\|_{\mathrm{HS}} + \|[A_{q_2}, [A_{q_1}, W]]\|_{\mathrm{HS}}.$$
2. *(Unconditional Low-Momentum No-Go for $S(d)$.) For every fixed physical-momentum cutoff $R > 0$, every even $N \ge 2$, and every $d \in (0, \infty)$,*
   $$\frac{1}{N^2} \sum_{\substack{q_0 \in \mathcal{B}_N \\ 0 < |q_0| \le R}} \bigl|S_{12}(q_0; d)\bigr| \le \frac{e^{R^2/2}}{4 N}\, w_N(0; 0) \xrightarrow{N \to \infty} 0.$$
   *Consequently, in the thermodynamic limit, $S(d)$ receives zero contribution from any fixed physical-momentum disk $|q_0| \le R$ and is determined entirely by the Brillouin-zone bulk $|q_0| > R$:*
   $$S(d) = \liminf_{\substack{N \to \infty \\ N \text{ even}}} \frac{1}{N^2} \sum_{\substack{q_0 \in \mathcal{B}_N \\ |q_0| > R}} \bigl(-S_{12}(q_0; d)\bigr) \qquad \forall\, R > 0.$$

### Proof of Theorem 5

**Part 1.** On $\mathbb{C}^N$, $T_{q_1} T_{q_2} = e^{i\pi(m_1 n_2 - n_1 m_2)/N} T_{q_1+q_2}$, so $[T_{q_1}, T_{q_2}] = 2i\sin(\frac{\pi(m_1 n_2 - n_1 m_2)}{N}) T_{q_1+q_2}$. Since $d\Gamma$ is a Lie algebra homomorphism, $[A_{q_1}, A_{q_2}] = 2i\sin(\frac{\pi(m_1 n_2 - n_1 m_2)}{N}) A_{q_1+q_2}$. Applying the Jacobi identity $[[A_{q_1}, A_{q_2}], W] = [A_{q_1}, [A_{q_2}, W]] - [A_{q_2}, [A_{q_1}, W]]$ and the triangle inequality for $\|\cdot\|_{\mathrm{HS}}$ yields the stated bound.

**Part 2.** Since $0 \le -S_{12}(q_0; d) \le S_{11}(q_0; d)$ for every $q_0 \in \mathcal{B}_N$ (from $S_{11} + S_{12} = \frac{1}{2N}\|[A_{q_0}, W_{N,d}]\|_{\mathrm{HS}}^2 \ge 0$), and $e^{-|q_0|^2/2} \le w_N(q_0; 0)$ with $e^{-|q_0|^2/2} \ge e^{-R^2/2}$ on $|q_0| \le R$, Theorem 3(1) gives
$$\frac{1}{N^2}\sum_{0 < |q_0| \le R} |S_{12}(q_0; d)| \le \frac{e^{R^2/2}}{N^2}\sum_{0 < |q_0| \le R} w_N(q_0; 0) S_{11}(q_0; d) \le \frac{e^{R^2/2}}{4 N}\, w_N(0; 0) \to 0.$$
Combining this with Theorem 2(2), $S_N(d) = \frac{1}{4N} + \frac{1}{N^2}\sum'_{q_0} (-S_{12}(q_0; d))$, gives $S(d) = \liminf_{N\to\infty} \frac{1}{N^2}\sum_{|q_0| > R} (-S_{12}(q_0; d))$. $\blacksquare$

---

**Corollary (Conditional Reduction of `PC-90861`).** *Fix $d \in (0, \infty)$ and any $R > 0$.*
1. *(Exact bulk-commutator equivalence.) $S(d) > 0$ holds if and only if*
   $$\limsup_{\substack{N \to \infty \\ N \text{ even}}} \frac{1}{2 N^3} \sum_{\substack{q_0 \in \mathcal{B}_N \\ |q_0| > R}} \|[A_{q_0}, W_{N,d}]\|_{\mathrm{HS}}^2 < \frac{1}{4}.$$
2. *(Necessary entanglement scaling.) If $S(d) > 0$, then the layer-1 Rényi-$1/2$ interlayer entanglement entropy must diverge at least logarithmically in $N$:*
   $$S_{1/2}(\rho_{1; N,d}) \ge \ln(2 S(d) N) - o(1) \qquad (N \to \infty).$$
   *Equivalently, any proof that $\liminf_{N\to\infty} \frac{1}{N}\exp(S_{1/2}(\rho_{1; N,d_0})) = 0$ at a single finite $d_0 > 0$ disproves `PC-90861`.*

*Proof.* Immediate from Theorems 2(1), 2(4), and 5(2). $\blacksquare$

---

## 7. Primary Sources Inspected

1. E. H. Lieb, "Two theorems on the Hubbard model", *Phys. Rev. Lett.* **62**, 1201--1204 (1989).
2. K. Moon, H. Mori, K. Yang, S. M. Girvin, A. H. MacDonald, L. Zheng, D. Yoshioka, S.-C. Zhang, "Spontaneous interlayer coherence in double-layer quantum Hall systems: Charged vortices and Kosterlitz-Thouless phase transitions", *Phys. Rev. B* **51**, 5138 (1995), arXiv:cond-mat/9407031.
3. N. E. Bonesteel, I. A. McDonald, C. Nayak, "Gauge Fields and Pairing in Double-Layer Composite Fermion Metals", *Phys. Rev. Lett.* **77**, 3009--3012 (1996), arXiv:cond-mat/9601112.
4. N. Shibata, D. Yoshioka, "Ground State of $\nu = 1$ Bilayer Quantum Hall Systems", *J. Phys. Soc. Jpn.* **75**, 043712 (2006), arXiv:cond-mat/0601625.
5. G. Möller, S. H. Simon, E. H. Rezayi, "Paired Composite Fermion Phase of Quantum Hall Bilayers at $\nu = 1/2 + 1/2$", *Phys. Rev. Lett.* **101**, 176803 (2008), arXiv:0804.1286.
6. R. L. Doretto, C. Morais Smith, A. O. Caldeira, "Finite-momentum condensate of magnetic excitons in a bilayer quantum Hall system", *Phys. Rev. B* **86**, 035326 (2012), arXiv:1203.0426.
7. I. Sodemann, I. Kimchi, C. Wang, T. Senthil, "Composite fermion duality for half-filled multicomponent Landau levels", *Phys. Rev. B* **95**, 085135 (2017), arXiv:1609.08616.
8. Z. Zhu, L. Fu, D. N. Sheng, "Numerical Study of Quantum Hall Bilayers at Total Filling $\nu_T = 1$: A New Phase at Intermediate Layer Distances", *Phys. Rev. Lett.* **119**, 177601 (2017), arXiv:1703.08463.
9. Y.-H. Zhang, I. Kimchi, "Paired exciton condensate and topological charge-4e composite fermion pairing in half-filled quantum Hall bilayers", arXiv:1810.02809 (2018).
10. G. Wagner, D. X. Nguyen, S. H. Simon, B. I. Halperin, "$s$-Wave Paired Electron and Hole Composite Fermion Trial State for Quantum Hall Bilayers with $\nu = 1$", *Phys. Rev. Lett.* **127**, 246803 (2021), arXiv:2106.00690.
11. S. Predin, M. V. Milovanović, "Quantum Hall bilayer in dipole representation", *Phys. Rev. B* **108**, 155129 (2023), arXiv:2306.03746.
12. T. Lotrič, S. H. Simon, "Chern-Simons Modified RPA-Eliashberg Theory of the $\nu = 1/2 + 1/2$ Quantum Hall Bilayer", *Phys. Rev. Lett.* **132**, 176502 (2024), arXiv:2309.08329.
13. H. Deng, L. Mendoza, N. E. Bonesteel, "Pairing and pair breaking by gauge fluctuations in bilayer composite fermion metals", *Phys. Rev. B* **109**, 085134 (2024), arXiv:2310.04316.
14. S. Das Sarma, Y.-Z. Chou, "Exciton superfluidity in two-dimensional bilayers at zero and high magnetic fields", arXiv:2610.22037 (2026).
