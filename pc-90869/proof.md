# Partial Progress on PC-90869: Exact GMP Algebra, Double-Commutator Charge-Gap Bound, Flux-Periodicity Vanishing of Perturbative Kohn Curvature, Exact Non-Interacting Benchmark, and Closed-Form Interacting $M=2$ Solution

## 1. Problem Statement and Scope of Results

We study the exact model of Physics Commons problem **PC-90869** (issue `#7224`): spinless fermions in the lowest Landau level (LLL) on a square torus of side $L = M a$ with $a = \sqrt{2\pi}$, $M \in 2\mathbb{Z}_{>0}$ even, and $N = M^2$ magnetic orbitals, with canonical fermionic operators $\{c_j, c_k^\dagger\} = \delta_{j,k}$ ($j, k \in \mathbb{Z}/N\mathbb{Z}$). For $(m, n) \in \mathbb{Z}^2$ and $q = \frac{2\pi}{L}(m, n)$, the LLL-projected density operator is
$$
\rho(q) = \sum_{j \in \mathbb{Z}/N\mathbb{Z}} e^{i\pi m n / N}\, e^{2\pi i m j / N}\, c_{j+n}^\dagger c_j.
$$
With $Q_1 = \frac{2\pi}{a}(1,0) \leftrightarrow (M,0)$ and $Q_2 = \frac{2\pi}{a}(0,1) \leftrightarrow (0,M)$, the Hamiltonian at potential strength $v > 0$ is
$$
H_M(v) = H_{\mathrm{int}} + H_{\mathrm{pot}}(v),
$$
where
$$
H_{\mathrm{int}} = \frac{1}{2L^2}\sum_{q \ne 0} \frac{2\pi}{|q|}\,e^{-|q|^2/2}\,\rho(q)\rho(-q), \qquad
H_{\mathrm{pot}}(v) = v\sum_{i=1,2}\bigl[\rho(Q_i) + \rho(-Q_i)\bigr].
$$
Let $E_M(n; v)$ be the lowest eigenvalue of $H_M(v)$ on the $n$-electron Fock sector $\mathcal{H}_n$, with ground-state energy density $e_M(v) := \frac{1}{N} E_M(N/2; v)$, and let
$$
\Delta_M(v) = E_M(N/2 + 1; v) + E_M(N/2 - 1; v) - 2 E_M(N/2; v)
$$
be the charge gap. With the displacement-derivative (current) operator $F = i v[\rho(Q_1) - \rho(-Q_1)]$ and diamagnetic operator $K_1 = -v[\rho(Q_1) + \rho(-Q_1)]$, for any $\varepsilon > 0$ and any normalised ground state $\psi \in \mathcal{G}_M(v) \subset \mathcal{H}_{N/2}$ with energy $E_0 = E_M(N/2; v)$, let $P_\varepsilon$ project onto states in $\mathcal{H}_{N/2}$ with energy at least $E_0 + \varepsilon$, and define
$$
A_M(\varepsilon, \psi) = \frac{1}{N}\Bigl[\langle\psi, K_1\psi\rangle - 2\,\bigl\langle F\psi,\, P_\varepsilon (H_M(v) - E_0)^{-1} P_\varepsilon F\psi\bigr\rangle\Bigr], \qquad
D(v) = \lim_{\varepsilon \to 0^+}\limsup_{M \to \infty}\sup_{\psi \in \mathcal{G}_M(v)} \bigl|A_M(\varepsilon, \psi)\bigr|.
$$

**Honest status.** The **Main Task** of PC-90869 — proving or disproving the existence of $v_0 > 0$ such that (a) $\lim_{M\to\infty}\Delta_M(v) = 0$ and (b) $D(v) = 0$ for all $v \in (0, v_0)$ — remains **OPEN**. Even at $v = 0$, proving $\lim_{M\to\infty}\Delta_M(0) = 0$ for the 2D LLL Coulomb interaction is a major open problem in mathematical physics. In this work we prove **five theorems** directly on the exact Hamiltonian $H_M(v)$ (without any field-theoretic, composite-fermion, or perturbative assumptions) on its algebraic, spectral, symmetry, sum-rule, and finite-size structure; several items were already stated in the remarks of the problem statement #7224 (see Section 1.1), and verify all algebraic and rational-arithmetic identities by a zero-dependency pure-rational Python certificate (`verify_certificate.py`, 16 positive checks and 13 negative controls, revision 2).


### 1.1 Relation to the remarks of the problem statement (revision 2)

Several statements below were already given, with derivations, in the **Remarks of the problem statement #7224**: Remark 5 states that the multiplet energy sum does not depend on the displacement below order $v^M$ and that a single level of a centre-of-mass doublet can depend on it from order $v^{M/2}$ (the orders in Theorem 3(3)), and that every level at $v = 0$ and half filling is at least twofold degenerate (Theorem 1(3)); Remark 6 states the $v \to -v$ symmetry from the displacement by $(a/2, a/2)$ and the particle–hole relation $E_M(N/2+1) = E_M(N/2-1)$ up to a correction that vanishes faster than any power of $1/M$ (Theorem 1(3)–(4)); Remark 3 states the free-band value $D(v) = 4v/\pi^2$ (Theorem 4). Our proofs of these items are alternative write-ups of known statements. What we add to them: the exact operator identities behind them (the folded Coulomb representation with the explicit zero-mode constant $c_M$, so that the particle–hole correction is identified exactly as $2Nc_M$ with an explicit bound, and the static structure factor sum rule, Theorem 1(2),(4)); the Kato-projection formulation of the orders in Theorem 3(3) (for single doublet levels, the proof via the squared splitting in revision 3 follows the route suggested by the maintainer); the finite-$M$ closed form and zero-shell count of the free band (Theorem 4(1)–(3)) and the $O(v/M)$ uniformity estimate behind $D = 4v/\pi^2$ (Theorem 4(4)); and the results not contained in the remarks, namely the double-commutator charge-gap bound (Theorem 2), the spectral-measure bracket and $C_4$ sum-rule bound (Theorem 3(1)–(2)), and the closed-form $M = 2$ solution (Theorem 5).

---

## 2. Theorem 1: Exact GMP Algebra, Folded Coulomb Representation, Symmetry Group, and Particle–Hole Charge-Gap Identity

**Theorem 1.** *Let $M \ge 2$ be even, $N = M^2$, and $v \in \mathbb{R}$.*

1. *(Exact GMP algebra and periodicity.)* Let $W(m, n) \in U(N)$ be the single-particle Weyl matrix $W(m, n)_{k,j} = e^{i\pi m n/N} e^{2\pi i m j/N}\delta_{k, j+n \bmod N}$, so that $\rho(q) = d\Gamma(W(m, n))$. Then $W(m,n)^\dagger = W(-m,-n)$, $\rho(q)^\dagger = \rho(-q)$,
   $$
   W(q_1)W(q_2) = e^{\frac{i}{2} q_1 \times q_2} W(q_1 + q_2), \qquad
   [\rho(q_1), \rho(q_2)] = 2i\sin\!\left(\frac{q_1 \times q_2}{2}\right)\rho(q_1 + q_2),
   $$
   where $q_1 \times q_2 = \frac{2\pi}{N}(m_1 n_2 - m_2 n_1)$. Moreover, for all $(k, \ell) \in \mathbb{Z}^2$,
   $$
   \rho(m + kN, n + \ell N) = (-1)^{k n + \ell m + k\ell N}\rho(m, n) = (-1)^{k n + \ell m}\rho(m, n),
   $$
   and $[\rho(\pm Q_1), \rho(\pm Q_2)] = 0$.

2. *(Exact folded Coulomb decomposition and LLL static structure factor sum rule.)* The Coulomb interaction folds identically onto $(\mathbb{Z}/N\mathbb{Z})^2$:
   $$
   H_{\mathrm{int}} = c_M \hat{N}_e^2 + \sum_{\substack{(m,n) \in (\mathbb{Z}/N\mathbb{Z})^2 \\ (m,n) \ne (0,0)}} \widetilde{V}_M(m, n)\,\rho(m, n)\rho(m, n)^\dagger \;\ge\; c_M \hat{N}_e^2,
   $$
   where $\hat{N}_e = \sum_{j=0}^{N-1} c_j^\dagger c_j$,
   $$
   \widetilde{V}_M(m, n) = \frac{1}{2L^2}\sum_{(k,\ell) \in \mathbb{Z}^2} \frac{2\pi}{|q_{m+kN, n+\ell N}|}\,e^{-|q_{m+kN, n+\ell N}|^2/2} > 0,
   \qquad
   c_M = \frac{1}{2\sqrt{2\pi}\,M^3}\sum_{(k,\ell)\in\mathbb{Z}^2\setminus\{(0,0)\}}\frac{e^{-\pi M^2(k^2+\ell^2)}}{\sqrt{k^2+\ell^2}} > 0.
   $$
   Furthermore, on the entire fermionic Fock space,
   $$
   \sum_{\substack{(m,n) \in (\mathbb{Z}/N\mathbb{Z})^2 \\ (m,n) \ne (0,0)}} \rho(m, n)\rho(m, n)^\dagger = (N + 1)\,\hat{N}_e(N - \hat{N}_e).
   $$

3. *(Exact symmetry group and concavity of $e_M(v)$.)* Let $\mathcal{T}_{m_1, n_1} := \Gamma(W(m_1, n_1))$ be the second-quantized magnetic translation unitary and $\mathcal{F} := \Gamma(F_1)$ the discrete Fourier transform $(F_1)_{j,k} = N^{-1/2} e^{2\pi i j k/N}$. Then:
   - $\mathcal{T}_{m_1, n_1} H_{\mathrm{int}} \mathcal{T}_{m_1, n_1}^{-1} = H_{\mathrm{int}}$ for all $(m_1, n_1) \in \mathbb{Z}^2$, while $\mathcal{T}_{m_1, n_1}\rho(Q_1)\mathcal{T}_{m_1, n_1}^{-1} = e^{-2\pi i n_1/M}\rho(Q_1)$ and $\mathcal{T}_{m_1, n_1}\rho(Q_2)\mathcal{T}_{m_1, n_1}^{-1} = e^{2\pi i m_1/M}\rho(Q_2)$.
   - $\mathcal{T}_{M,0}$ and $\mathcal{T}_{0,M}$ commute with $H_M(v)$ and with each other on every $\mathcal{H}_n$.
   - $\mathcal{T}_{1,0}\mathcal{T}_{0,1} = e^{2\pi i \hat{N}_e/N}\mathcal{T}_{0,1}\mathcal{T}_{1,0}$; in particular, on $\mathcal{H}_{N/2}$, $\mathcal{T}_{1,0}\mathcal{T}_{0,1} = -\mathcal{T}_{0,1}\mathcal{T}_{1,0}$, so every eigenvalue of $H_M(0)$ at half filling has even multiplicity.
   - $\mathcal{F} \rho(m, n)\mathcal{F}^{-1} = \rho(n, -m)$, hence $\mathcal{F} H_M(v)\mathcal{F}^{-1} = H_M(v)$ and $\mathcal{F} K_1 \mathcal{F}^{-1} = K_2 := -v[\rho(Q_2) + \rho(-Q_2)]$.
   - Because $M$ is even, $\mathcal{T}_{M/2, M/2} H_M(v)\mathcal{T}_{M/2, M/2}^{-1} = H_M(-v)$. Consequently, for every $n$, $E_M(n; v)$ is an **even, concave, and non-increasing** function of $v \ge 0$.

4. *(Exact antiunitary particle–hole identity.)* Let $\mathcal{P}$ be the antiunitary particle–hole operator defined by $\mathcal{P} c_j \mathcal{P}^{-1} = c_j^\dagger$, $\mathcal{P} i \mathcal{P}^{-1} = -i$, and $\mathcal{P}|0\rangle = c_0^\dagger \cdots c_{N-1}^\dagger |0\rangle$, and let $\mathcal{U}_{\mathrm{PH}} := \mathcal{T}_{M/2, M/2}\mathcal{P}$. Then
   $$
   \mathcal{U}_{\mathrm{PH}} H_M(v)\mathcal{U}_{\mathrm{PH}}^{-1} = H_M(v) + c_M\bigl(N^2 - 2N\hat{N}_e\bigr).
   $$
   In particular, $[\mathcal{U}_{\mathrm{PH}}, H_M(v)] = 0$ identically on $\mathcal{H}_{N/2}$, and for every even $M \ge 2$ and every $v \in \mathbb{R}$,
   $$
   E_M(N/2 + 1; v) - E_M(N/2 - 1; v) = 2 N c_M = \frac{1}{\sqrt{2\pi}\,M}\sum_{(k,\ell)\ne (0,0)}\frac{e^{-\pi M^2(k^2+\ell^2)}}{\sqrt{k^2+\ell^2}},
   $$
   with the explicit super-exponential bound $0 < 2 N c_M \le \frac{9}{\sqrt{2\pi}\,M} e^{-\pi M^2} < \frac{4}{M} e^{-\pi M^2}$. (At $M = 2$: $2Nc_2 = 8c_0 \in (2.78, 2.79)\times 10^{-6}$, certified by P16.)

### Proof of Theorem 1

*(1)* Write $W(m, n) = \omega^{mn/2} S^n C^m$, where $\omega = e^{2\pi i/N}$, $C_{k,j} = \omega^j\delta_{k,j}$, and $S_{k,j} = \delta_{k, j+1 \bmod N}$. Since $C S = \omega S C$, we have $C^{m_1} S^{n_2} = \omega^{m_1 n_2} S^{n_2} C^{m_1}$, so
$$
W(m_1, n_1) W(m_2, n_2) = \omega^{(m_1 n_1 + m_2 n_2 + 2 m_1 n_2)/2} S^{n_1+n_2} C^{m_1+m_2} = \omega^{(m_1 n_2 - m_2 n_1)/2} W(m_1+m_2, n_1+n_2).
$$
Using $L^2 = 2\pi M^2 = 2\pi N$, we have $q_1 \times q_2 = \frac{4\pi^2}{L^2}(m_1 n_2 - m_2 n_1) = \frac{2\pi}{N}(m_1 n_2 - m_2 n_1)$, so $\omega^{(m_1 n_2 - m_2 n_1)/2} = e^{\frac{i}{2} q_1\times q_2}$. Since $d\Gamma$ is a Lie-algebra homomorphism ($[d\Gamma(A), d\Gamma(B)] = d\Gamma([A, B])$), the GMP commutator follows immediately. Since $C^N = S^N = I$ and $N = M^2$ is even,
$$
W(m + kN, n + \ell N) = e^{i\pi(mn + knN + \ell m N + k\ell N^2)/N} S^n C^m = (-1)^{kn + \ell m} W(m, n).
$$
For $Q_1 = (M,0)$ and $Q_2 = (0,M)$, $Q_1 \times Q_2 = \frac{2\pi}{N} M^2 = 2\pi$, so $\sin(\frac{Q_1\times Q_2}{2}) = 0$ and $[\rho(\pm Q_1), \rho(\pm Q_2)] = 0$.

*(2)* Since $\rho(m + kN, n + \ell N) = \pm \rho(m, n)$, the positive operator $\rho(q)\rho(-q) = \rho(q)\rho(q)^\dagger$ depends only on $(m \bmod N, n \bmod N)$. For $(m,n) \equiv (0,0) \pmod N$ with $(m,n) \ne (0,0)$, $\rho(kN, \ell N) = \hat{N}_e$ and $|q_{kN, \ell N}| = \sqrt{2\pi}\,M\sqrt{k^2+\ell^2}$, so $|q|^2/2 = \pi M^2(k^2+\ell^2)$ and, with $L^2 = 2\pi M^2$, each such term contributes $\frac{1}{2L^2}\cdot\frac{2\pi}{\sqrt{2\pi}\,M\sqrt{k^2+\ell^2}}\,e^{-\pi M^2(k^2+\ell^2)}\hat{N}_e^2 = \frac{1}{2\sqrt{2\pi}\,M^3}\frac{e^{-\pi M^2(k^2+\ell^2)}}{\sqrt{k^2+\ell^2}}\hat{N}_e^2$, yielding $c_M \hat{N}_e^2$ (revision 2: the factor $\frac{1}{2}$ of $H_{\mathrm{int}}$ was dropped in the first version). Summing the absolutely convergent Gaussian-damped series over $(k, \ell) \in \mathbb{Z}^2$ gives the folded representation.

For the static structure factor sum rule, the $N^2$ matrices $\{N^{-1/2} W(m, n)\}_{0 \le m,n < N}$ form an orthonormal basis of $M_N(\mathbb{C})$ under the Hilbert–Schmidt inner product, so $\sum_{m,n=0}^{N-1} W(m,n)_{ab}\overline{W(m,n)_{cd}} = N\delta_{ac}\delta_{bd}$. Therefore,
$$
\sum_{m,n=0}^{N-1} \rho(m,n)\rho(m,n)^\dagger = N\sum_{a,b=0}^{N-1} c_a^\dagger c_b c_b^\dagger c_a = N\sum_{a=0}^{N-1} c_a^\dagger (N - \hat{N}_e) c_a = N\,\hat{N}_e(N + 1 - \hat{N}_e).
$$
Subtracting the $(m,n)=(0,0)$ term $\rho(0,0)\rho(0,0)^\dagger = \hat{N}_e^2$ gives
$$
\sum_{(m,n)\ne (0,0)} \rho(m,n)\rho(m,n)^\dagger = N\hat{N}_e(N+1-\hat{N}_e) - \hat{N}_e^2 = (N+1)\,\hat{N}_e(N-\hat{N}_e).
$$

*(3)* By $W(q_1)W(q_2)W(q_1)^{-1} = e^{i q_1\times q_2} W(q_2)$, we obtain $\mathcal{T}_{m_1, n_1}\rho(m,n)\mathcal{T}_{m_1,n_1}^{-1} = e^{\frac{2\pi i}{N}(m_1 n - n_1 m)}\rho(m,n)$. Thus $\rho(q)\rho(-q)$ is invariant for all $(m_1, n_1)$, proving $[\mathcal{T}_{m_1, n_1}, H_{\mathrm{int}}] = 0$, while for $(m, n) = (M,0)$ and $(0,M)$ the phases are $e^{-2\pi i n_1/M}$ and $e^{2\pi i m_1/M}$. Taking $(m_1, n_1) = (M,0)$ or $(0,M)$ gives trivial phases (commuting with $H_M(v)$), and $Q_1 \times Q_2 = 2\pi$ implies $\mathcal{T}_{M,0}\mathcal{T}_{0,M} = \mathcal{T}_{0,M}\mathcal{T}_{M,0}$. For $(1,0)$ and $(0,1)$, $W(1,0)W(0,1) = e^{2\pi i/N} W(0,1)W(1,0)$, so on $\mathcal{H}_n$ their $n$-fold tensor products obey $\mathcal{T}_{1,0}\mathcal{T}_{0,1} = e^{2\pi i n/N}\mathcal{T}_{0,1}\mathcal{T}_{1,0}$. At $n = N/2$ this is $-\mathcal{T}_{0,1}\mathcal{T}_{1,0}$, so every eigenspace of $H_M(0)$ on $\mathcal{H}_{N/2}$ carries a representation of an anticommuting unitary pair and hence has even dimension.

For the discrete Fourier transform $(F_1)_{a,b} = N^{-1/2}\omega^{ab}$, direct matrix multiplication gives $F_1 S F_1^\dagger = C$ and $F_1 C F_1^\dagger = S^{-1}$, hence $F_1 W(m,n) F_1^\dagger = \omega^{mn/2} C^n S^{-m} = \omega^{-mn/2} S^{-m} C^n = W(n, -m)$, which preserves $|q|$ and maps $Q_1 \mapsto -Q_2$, $Q_2 \mapsto Q_1$, giving $\mathcal{F} H_M(v)\mathcal{F}^{-1} = H_M(v)$ and $\mathcal{F} K_1\mathcal{F}^{-1} = K_2$.

For even $M$, $(m_1, n_1) = (M/2, M/2)$ gives $e^{\mp 2\pi i (M/2)/M} = -1$ on both $\rho(Q_1)$ and $\rho(Q_2)$, so $\mathcal{T}_{M/2, M/2} H_M(v)\mathcal{T}_{M/2, M/2}^{-1} = H_M(-v)$. Thus $E_M(n; -v) = E_M(n; v)$. Since $H_M(v)$ is affine in $v$, its lowest eigenvalue $E_M(n; v) = \inf_{\|\psi\|=1} \langle\psi, H_M(v)\psi\rangle$ is concave in $v$; being even and concave, it is non-increasing on $[0, \infty)$.

*(4)* Under the antiunitary map $\mathcal{P}$,
$$
\mathcal{P}\rho(m,n)\mathcal{P}^{-1} = \sum_j e^{-i\pi mn/N} e^{-2\pi i m j/N} c_{j+n} c_j^\dagger = N\,\delta_{(m,n)\equiv (0,0)\bmod N} - \rho(-m, -n).
$$
For $(m, n) \not\equiv (0,0) \pmod N$, $\mathcal{P}\rho(m,n)\rho(-m,-n)\mathcal{P}^{-1} = \rho(-m,-n)\rho(m,n) = \rho(m,n)\rho(-m,-n)$, while $\mathcal{P} H_{\mathrm{pot}}(v)\mathcal{P}^{-1} = -H_{\mathrm{pot}}(v)$. For $(m,n) \equiv (0,0) \pmod N$, $\mathcal{P} \hat{N}_e^2 \mathcal{P}^{-1} = (N - \hat{N}_e)^2 = \hat{N}_e^2 + N^2 - 2N\hat{N}_e$. Composing with $\mathcal{T}_{M/2, M/2}$ restores $+H_{\mathrm{pot}}(v)$ and leaves $H_{\mathrm{int}}$ invariant, giving $\mathcal{U}_{\mathrm{PH}} H_M(v)\mathcal{U}_{\mathrm{PH}}^{-1} = H_M(v) + c_M(N^2 - 2N\hat{N}_e)$. Restricting to $\mathcal{H}_{N/2}$ yields $N^2 - 2N(N/2) = 0$. Mapping $\mathcal{H}_{N/2-1}$ bijectively onto $\mathcal{H}_{N/2+1}$ by $\mathcal{U}_{\mathrm{PH}}$ gives, for $\phi = \mathcal{U}_{\mathrm{PH}}\psi \in \mathcal{H}_{N/2+1}$ with $\psi \in \mathcal{H}_{N/2-1}$,
$$
\langle\psi, H_M(v)\psi\rangle = \langle\phi, \mathcal{U}_{\mathrm{PH}} H_M(v)\mathcal{U}_{\mathrm{PH}}^{-1}\phi\rangle = \langle\phi, H_M(v)\phi\rangle + c_M\bigl(N^2 - 2N(N/2+1)\bigr) = \langle\phi, H_M(v)\phi\rangle - 2N c_M,
$$
hence $E_M(N/2 + 1; v) - E_M(N/2 - 1; v) = 2 N c_M$. Finally, grouping $(k,\ell) \ne (0,0)$ by $r = \max(|k|, |\ell|) \ge 1$ (each shell has $8r$ points with $\sqrt{k^2+\ell^2} \ge r$ and $k^2+\ell^2 \ge r^2 \ge r$),
$$
\sum_{(k,\ell)\ne (0,0)}\frac{e^{-\pi M^2(k^2+\ell^2)}}{\sqrt{k^2+\ell^2}} \le \sum_{r=1}^\infty \frac{8r}{r}\,e^{-\pi M^2 r} = \frac{8 e^{-\pi M^2}}{1 - e^{-\pi M^2}} \le 9 e^{-\pi M^2} \quad (M \ge 2),
$$
so $2 N c_M \le \frac{9}{\sqrt{2\pi}\,M} e^{-\pi M^2} < \frac{4}{M} e^{-\pi M^2}$. $\square$

---

## 3. Theorem 2: Exact Fock-Space Double-Commutator Identity and Universal Charge-Gap Upper Bound

**Theorem 2.** *Let $M \ge 2$ be even, $N = M^2$, and $v \in \mathbb{R}$.*

1. *(Exact Fock-space double-commutator identities.)* For every $(m, n) \notin (N\mathbb{Z})^2$, the following operator identity holds on the entire fermionic Fock space:
   $$
   \sum_{k=0}^{N-1} \Bigl(c_k\bigl[\rho(m,n)\rho(m,n)^\dagger,\, c_k^\dagger\bigr] + c_k^\dagger\bigl[\rho(m,n)\rho(m,n)^\dagger,\, c_k\bigr]\Bigr) = N\,I - 4\,\rho(m,n)\rho(m,n)^\dagger,
   $$
   whereas for $(m, n) \in (N\mathbb{Z})^2$ (so $\rho(m,n) = \hat{N}_e$), the same sum equals $N\,I + 2\hat{N}_e(N - 2\hat{N}_e)$ (which reduces to $N\,I$ on $\mathcal{H}_{N/2}$), and for the one-body potential,
   $$
   \sum_{k=0}^{N-1} \Bigl(c_k\bigl[H_{\mathrm{pot}}(v),\, c_k^\dagger\bigr] + c_k^\dagger\bigl[H_{\mathrm{pot}}(v),\, c_k\bigr]\Bigr) = -2 H_{\mathrm{pot}}(v).
   $$

2. *(Universal charge-gap upper bound.)* For every normalized half-filled ground state $\psi_0 \in \mathcal{G}_M(v) \subset \mathcal{H}_{N/2}$,
   $$
   \Delta_M(v) \;\le\; 2 E_M(1; 0) - 8 e_M(v) + 2 N c_M + \frac{4}{N}\langle\psi_0, H_{\mathrm{pot}}(v)\psi_0\rangle,
   $$
   where $E_M(1; 0) = \frac{1}{2L^2}\sum_{q\ne 0}\frac{2\pi}{|q|}e^{-|q|^2/2} \to \sqrt{\frac{\pi}{8}}$ as $M \to \infty$ is the exact $v = 0$ one-electron energy. In particular, at $v = 0$,
   $$
   \Delta_M(0) \;\le\; 2 E_M(1; 0) - 8 e_M(0) + 2 N c_M \;\le\; 2 E_M(1; 0),
   $$
   so $\limsup_{M\to\infty}\Delta_M(0) \le \sqrt{\frac{\pi}{2}} - 8\liminf_{M\to\infty} e_M(0) \le \sqrt{\frac{\pi}{2}}$. Moreover, at $M = 2$ and $v = 0$, the bound holds with **exact equality** (Theorem 5).

### Proof of Theorem 2

*(1)* Let $W = W(m, n)$ with $(m, n) \notin (N\mathbb{Z})^2$, so $W W^\dagger = W^\dagger W = I$ and $\mathrm{Tr}(W) = 0$. Write $\rho = d\Gamma(W)$ and $\rho^\dagger = d\Gamma(W^\dagger)$. From $[\rho, c_k^\dagger] = (W c^\dagger)_k := \sum_a W_{ak} c_a^\dagger$ and $[\rho, c_k] = -(W c)_k := -\sum_b W_{kb} c_b$, we have
$$
[\rho\rho^\dagger, c_k^\dagger] = \rho(W^\dagger c^\dagger)_k + (W c^\dagger)_k\rho^\dagger.
$$
Multiplying on the left by $c_k$, summing over $k = 0, \dots, N-1$, and commuting $c_k \rho = \rho c_k + (W c)_k$ in the first term:
- $\sum_k c_k (W c^\dagger)_k = \sum_{k,a} W_{ak}(\delta_{ka} - c_a^\dagger c_k) = \mathrm{Tr}(W) - \rho = -\rho$,
- $\sum_k c_k (W^\dagger c^\dagger)_k = \mathrm{Tr}(W^\dagger) - \rho^\dagger = -\rho^\dagger$,
- $\sum_k (W c)_k (W^\dagger c^\dagger)_k = \sum_{k,a,b} W_{ka}\overline{W_{kb}}\, c_a c_b^\dagger = \sum_{a,b}(W^\dagger W)_{ba}(\delta_{ab} - c_b^\dagger c_a) = N - \hat{N}_e$.

Hence $\sum_k c_k[\rho\rho^\dagger, c_k^\dagger] = (N - \hat{N}_e) - 2\rho\rho^\dagger$. Similarly, from $[\rho\rho^\dagger, c_k] = -\rho(W^\dagger c)_k - (W c)_k\rho^\dagger$ and $c_k^\dagger\rho = \rho c_k^\dagger - (W c^\dagger)_k$:
- $\sum_k c_k^\dagger (W c)_k = \rho$ and $\sum_k c_k^\dagger (W^\dagger c)_k = \rho^\dagger$,
- $\sum_k (W c^\dagger)_k (W^\dagger c)_k = \sum_{k,a,b} W_{ak}(W^\dagger)_{kb} c_a^\dagger c_b = \sum_a c_a^\dagger c_a = \hat{N}_e$.

Hence $\sum_k c_k^\dagger[\rho\rho^\dagger, c_k] = \hat{N}_e - 2\rho\rho^\dagger$. Adding the two identities eliminates $\hat{N}_e$ and gives $N\,I - 4\rho\rho^\dagger$.

For $(m, n) \in (N\mathbb{Z})^2$, $[\hat{N}_e^2, c_k^\dagger] = c_k^\dagger(2\hat{N}_e + 1)$ and $[\hat{N}_e^2, c_k] = -c_k(2\hat{N}_e - 1)$, so
$$
\sum_{k=0}^{N-1}\bigl(c_k[\hat{N}_e^2, c_k^\dagger] + c_k^\dagger[\hat{N}_e^2, c_k]\bigr) = (N - \hat{N}_e)(2\hat{N}_e + 1) - \hat{N}_e(2\hat{N}_e - 1) = N\,I + 2\hat{N}_e(N - 2\hat{N}_e),
$$
which equals $N\,I$ on $\mathcal{H}_{N/2}$.

For $H_{\mathrm{pot}}(v) = \sum_\alpha \epsilon_\alpha d_\alpha^\dagger d_\alpha$ (in its Bloch eigenbasis with $\sum_\alpha \epsilon_\alpha = 0$), $\sum_\alpha\bigl(d_\alpha[H_{\mathrm{pot}}, d_\alpha^\dagger] + d_\alpha^\dagger[H_{\mathrm{pot}}, d_\alpha]\bigr) = \sum_\alpha \epsilon_\alpha(1 - 2 d_\alpha^\dagger d_\alpha) = -2 H_{\mathrm{pot}}(v)$, and the sum is invariant under unitary orbital rotations.

*(2)* For any normalized $\psi_0 \in \mathcal{G}_M(v) \subset \mathcal{H}_{N/2}$, applying the variational principle to $c_k^\dagger\psi_0 \in \mathcal{H}_{N/2+1}$ and $c_k\psi_0 \in \mathcal{H}_{N/2-1}$ gives
$$
(E_M(N/2+1; v) - E_0)\langle\psi_0, c_k c_k^\dagger\psi_0\rangle \le \langle\psi_0, c_k[H_M(v), c_k^\dagger]\psi_0\rangle,
$$
$$
(E_M(N/2-1; v) - E_0)\langle\psi_0, c_k^\dagger c_k\psi_0\rangle \le \langle\psi_0, c_k^\dagger[H_M(v), c_k]\psi_0\rangle.
$$
Summing over $k = 0, \dots, N-1$ and using $\sum_k c_k c_k^\dagger = \sum_k c_k^\dagger c_k = N/2$ on $\mathcal{H}_{N/2}$ yields
$$
\frac{N}{2}\Delta_M(v) \le N\sum_{(m,n)\ne (0,0)} \widetilde{V}_M(m,n) + N c_M - 4\langle\psi_0, (H_{\mathrm{int}} - c_M\hat{N}_e^2)\psi_0\rangle - 2\langle\psi_0, H_{\mathrm{pot}}(v)\psi_0\rangle.
$$
Since $E_M(1; 0) = c_M + \sum_{(m,n)\ne (0,0)}\widetilde{V}_M(m,n)$ (because $\rho(q)\rho(q)^\dagger = I$ on $\mathcal{H}_1$) and $H_{\mathrm{int}} = H_M(v) - H_{\mathrm{pot}}(v)$ with $\hat{N}_e^2 = N^2/4$ on $\mathcal{H}_{N/2}$, dividing by $N/2$ yields
$$
\Delta_M(v) \le 2 E_M(1; 0) - 8 e_M(v) + 2 N c_M + \frac{4}{N}\langle\psi_0, H_{\mathrm{pot}}(v)\psi_0\rangle.
$$
At $v = 0$, $H_{\mathrm{int}} \ge c_M \hat{N}_e^2 \implies 8 e_M(0) \ge 2 N c_M$, so $\Delta_M(0) \le 2 E_M(1; 0)$. Finally, $E_M(1; 0) = \frac{1}{2L^2}\sum_{q\ne 0}\frac{2\pi}{|q|}e^{-|q|^2/2} \to \frac{1}{2}\int_{\mathbb{R}^2}\frac{d^2 q}{(2\pi)^2}\frac{2\pi}{|q|}e^{-|q|^2/2} = \frac{1}{2}\int_0^\infty e^{-q^2/2}\,dq = \sqrt{\frac{\pi}{8}}$. $\square$

---

## 4. Theorem 3: Flux-Threading Representation, Optical Sum-Rule / Susceptibility Control, and Perturbative Vanishing of Kohn Curvature

For $\theta \in \mathbb{R}$, define the flux-threaded (displaced-potential) Hamiltonian
$$
H_M(v; \theta) := H_{\mathrm{int}} + v\bigl(e^{i\theta}\rho(Q_1) + e^{-i\theta}\rho(-Q_1) + \rho(Q_2) + \rho(-Q_2)\bigr),
$$
so that $\partial_\theta H_M(v; 0) = F$ and $\partial_\theta^2 H_M(v; 0) = K_1$.

**Theorem 3.** *Let $M \ge 2$ be even, $N = M^2$, and $v > 0$.*

1. *(Spectral-measure and Kohn-curvature decomposition.)* Let $P_{\mathcal{G}}$ project onto the ground-state eigenspace $\mathcal{G}_M(v) \subset \mathcal{H}_{N/2}$ of $H_M(v)$ with energy $E_0$, and define the exact second-order Kohn curvature operator on $\mathcal{G}_M(v)$:
   $$
   H_{\mathrm{eff}}^{(2)} := P_{\mathcal{G}}\Bigl(K_1 - 2 F(I - P_{\mathcal{G}})(H_M(v) - E_0)^{-1}(I - P_{\mathcal{G}})F\Bigr)P_{\mathcal{G}}.
   $$
   For every $\psi \in \mathcal{G}_M(v)$ with $\|\psi\| = 1$ and every $\varepsilon > 0$, letting $d\mu_\psi(\omega)$ be the spectral measure of $H_M(v) - E_0$ in the state $F\psi$,
   $$
   A_M(\varepsilon, \psi) = \frac{1}{N}\langle\psi, H_{\mathrm{eff}}^{(2)}\psi\rangle + \frac{2}{N}\int_{(0, \varepsilon)}\frac{d\mu_\psi(\omega)}{\omega}.
   $$
   Consequently, $A_M(\varepsilon, \psi)$ is non-decreasing in $\varepsilon > 0$ and satisfies the two-sided bracket
   $$
   \frac{1}{N}\langle\psi, H_{\mathrm{eff}}^{(2)}\psi\rangle \;\le\; A_M(\varepsilon, \psi) \;\le\; \frac{1}{N}\langle\psi, K_1\psi\rangle.
   $$

2. *(Exact $C_4$-averaged diamagnetic sum rule and concavity/susceptibility bound.)* For every $\psi \in \mathcal{G}_M(v)$ and every $\varepsilon > 0$,
   $$
   \frac{1}{2}\bigl(A_M(\varepsilon, \psi) + A_M(\varepsilon, \mathcal{F}\psi)\bigr) \;\le\; -\frac{1}{2N}\langle\psi, H_{\mathrm{pot}}(v)\psi\rangle \;=\; -\frac{1}{2}v\,\partial_v e_M(v) \;\le\; \frac{1}{2}\bigl(e_M(0) - e_M(2v)\bigr),
   $$
   where $\partial_v e_M(v) \in [\partial^+ e_M(v), \partial^- e_M(v)] \le 0$ is a supergradient of the concave even function $e_M(v)$. In particular, if the static density susceptibility $\chi_Q(v) := \frac{2(e_M(0) - e_M(2v))}{(2v)^2}$ remains uniformly bounded as $M \to \infty$, then the $C_4$-averaged diamagnetic sum rule is $O(v^2)$, strictly smaller than the $\Theta(v)$ free-band Drude weight (Theorem 4) as $v \to 0^+$.

3. *(Exact flux periodicity and fixed-$M$ perturbative vanishing of Kohn curvature.)* For all $(v, \theta) \in \mathbb{R}^2$,
   $$
   \mathcal{T}_{0,1}\, H_M(v; \theta)\,\mathcal{T}_{0,1}^{-1} = H_M\!\left(v;\,\theta - \frac{2\pi}{M}\right).
   $$
   Consequently, for any isolated $v = 0$ eigenvalue $E_*$ of $H_{\mathrm{int}}$ on $\mathcal{H}_{N/2}$ (or within a fixed lattice-momentum sector) with eigenspace dimension $d_*$ and Kato spectral projection $P_*(v; \theta)$ for $|v| < r_M$, the multiplet trace $\Sigma_*(v; \theta) := \mathrm{Tr}\bigl(P_*(v; \theta) H_M(v; \theta)\bigr)$ is real-analytic in $(v, \theta)$ and $2\pi/M$-periodic in $\theta$, and its Taylor coefficients in $\Sigma_*(v; \theta) = \sum_{k=0}^\infty v^k \sigma_k(\theta)$ are constant in $\theta$ for all $0 \le k \le M - 1$ (these orders are stated in Remark 5 of #7224; we give a proof). Hence
   $$
   \frac{1}{N d_*}\,\partial_\theta^2 \Sigma_*(v; \theta)\Big|_{\theta=0} = O(v^M) \qquad (v \to 0).
   $$
   *Centre-of-mass doublets (revision 3).* Let $d_* = 2$ (for example a centre-of-mass doublet, whose degeneracy at $v = 0$ follows from $\mathcal{T}_{1,0}\mathcal{T}_{0,1} = -\mathcal{T}_{0,1}\mathcal{T}_{1,0}$ on $\mathcal{H}_{N/2}$), and for real $|v| < r_M$ let $E_+(v; \theta) \ge E_-(v; \theta)$ be the two eigenvalues of $H_M(v; \theta)$ on $\mathrm{Ran}\,P_*(v; \theta)$.
   - (a) The squared splitting $\mathcal{S}_*(v; \theta) := (E_+ - E_-)^2 = 2\,\mathrm{Tr}\bigl(P_*(v; \theta) H_M(v; \theta)^2\bigr) - \Sigma_*(v; \theta)^2$ is real-analytic in $(v, \theta)$ and $2\pi/M$-periodic in $\theta$; its Taylor coefficients $s_k(\theta)$ in $\mathcal{S}_* = \sum_k v^k s_k(\theta)$ are trigonometric polynomials of degree $\le k$, constant in $\theta$ for $0 \le k \le M - 1$, and $s_0 = 0$.
   - (b) Each level depends on $\theta$ only from order $v^{M/2}$: there are $C_M, v_M > 0$ such that $|E_\pm(v; \theta) - E_\pm(v; \theta')| \le C_M |v|^{M/2}$ for all $\theta, \theta' \in \mathbb{R}$ and $|v| \le v_M$. More precisely, if $s_k \ne 0$ for some $k \le M - 1$, the smallest such $k =: j$ is even with $s_j > 0$; then for $0 < |v| \le v_M$ the two levels are split and real-analytic in $\theta$, and $\sup_\theta |\partial_\theta^r E_\pm(v; \theta)| \le C_{M,r} |v|^{M - j/2}$ for every $r \ge 1$, with $M - j/2 \ge M/2 + 1$. If $s_k = 0$ for all $k \le M - 1$, then $0 \le \mathcal{S}_* \le C |v|^M$ and the bound holds with exponent $M/2$.
   - (c) *(Single-level Kohn curvature.)* If $s_j \ne 0$ for some $j \le M - 1$, or if $s_k = 0$ for all $k \le M - 1$ and $s_M(0) > 0$, then $\partial_\theta^2 E_\pm(v; \theta)|_{\theta = 0} = O(|v|^{M/2})$. If $s_k = 0$ for all $k \le M - 1$ and $s_M(0) = 0$ (for example when the doublet stays degenerate at $\theta = 0$, as in Theorem 5), we make **no** claim about the order of the single-level curvature at $\theta = 0$; the argument below does not bound it.

   The orders $v^M$ and $v^{M/2}$ are stated in Remark 5 of #7224. The proof of (a)–(c) follows the route suggested in the review of 2026-12-29 (degree and periodicity argument applied to the squared splitting). The earlier argument from the $4\pi/M$-periodicity of a single level is withdrawn: periodicity restricts which harmonics occur, not the order in $v$ at which they first appear.

### Proof of Theorem 3

*(1)* By spectral decomposition of $H_M(v) - E_0$ on $\mathcal{H}_{N/2}$, $I - P_{\mathcal{G}} = P_{(0, \varepsilon)} + P_\varepsilon$, where $P_{(0,\varepsilon)}$ projects onto eigenvalues in $(E_0, E_0 + \varepsilon)$. Thus
$$
\langle F\psi, (I - P_{\mathcal{G}})(H_M(v) - E_0)^{-1}(I - P_{\mathcal{G}})F\psi\rangle = \int_{(0, \varepsilon)}\frac{d\mu_\psi(\omega)}{\omega} + \langle F\psi, P_\varepsilon (H_M(v) - E_0)^{-1} P_\varepsilon F\psi\rangle.
$$
Substituting into $A_M(\varepsilon, \psi)$ gives the exact decomposition. Since $d\mu_\psi \ge 0$ and $\omega > 0$ on $(0, \infty)$, monotonicity and the two-sided bracket follow immediately.

*(2)* Since $\mathcal{F} H_M(v)\mathcal{F}^{-1} = H_M(v)$, $\mathcal{F}\psi \in \mathcal{G}_M(v)$ is also a normalized ground state, and $\langle\mathcal{F}\psi, K_1\mathcal{F}\psi\rangle = \langle\psi, \mathcal{F}^{-1} K_1 \mathcal{F}\psi\rangle = \langle\psi, K_2\psi\rangle$. Because $K_1 + K_2 = -H_{\mathrm{pot}}(v)$, averaging the upper bound from *(1)* over $\{\psi, \mathcal{F}\psi\}$ gives
$$
\frac{1}{2}\bigl(A_M(\varepsilon, \psi) + A_M(\varepsilon, \mathcal{F}\psi)\bigr) \le -\frac{1}{2N}\langle\psi, H_{\mathrm{pot}}(v)\psi\rangle.
$$
For every $u \in \mathbb{R}$, the variational principle gives $e_M(u) \le e_M(v) + (u - v)\frac{1}{N}\langle\psi, \frac{1}{v}H_{\mathrm{pot}}(v)\psi\rangle$, so $g := \frac{1}{N v}\langle\psi, H_{\mathrm{pot}}(v)\psi\rangle$ is a supergradient of the concave function $e_M$ at $v$. Evaluating the supergradient inequality at $u = 2v$ gives $e_M(2v) \le e_M(v) + v g$, so $-v g \le e_M(v) - e_M(2v) \le e_M(0) - e_M(2v)$ (using $e_M(v) \le e_M(0)$ by Theorem 1(3)). Multiplying by $\frac{1}{2}$ yields the claim.

*(3)* By Theorem 1(3), $\mathcal{T}_{0,1}\rho(Q_1)\mathcal{T}_{0,1}^{-1} = e^{-2\pi i/M}\rho(Q_1)$ and $\mathcal{T}_{0,1}\rho(Q_2)\mathcal{T}_{0,1}^{-1} = \rho(Q_2)$, while $[\mathcal{T}_{0,1}, H_{\mathrm{int}}] = 0$. Therefore $\mathcal{T}_{0,1} H_M(v; \theta)\mathcal{T}_{0,1}^{-1} = H_M(v; \theta - 2\pi/M)$. Since $H_M(v; \theta)$ is an analytic family of finite-dimensional Hermitian matrices with perturbation $v V(\theta)$ of trigonometric degree $1$ in $\theta$, Kato's contour integral
$$
P_*(v; \theta) = \frac{1}{2\pi i}\oint_\Gamma (z - H_M(v; \theta))^{-1}\,dz = \frac{1}{2\pi i}\oint_\Gamma \sum_{k=0}^\infty v^k (z - H_{\mathrm{int}})^{-1}\bigl(V(\theta)(z - H_{\mathrm{int}})^{-1}\bigr)^k\,dz
$$
converges uniformly for $|v| < r_M$ and all $\theta \in \mathbb{R}$. The $v^k$ coefficient of $\Sigma_*(v; \theta) = \mathrm{Tr}(P_*(v; \theta) H_M(v; \theta))$ is a linear combination of products of at most $k$ factors of $V(\theta)$, hence a trigonometric polynomial $\sigma_k(\theta) = \sum_{|n|\le k} c_{k,n} e^{i n \theta}$ of degree $\le k$. On the other hand, unitary equivalence gives $\Sigma_*(v; \theta - 2\pi/M) = \Sigma_*(v; \theta)$, so $c_{k,n} = 0$ unless $M \mid n$. For $0 \le k \le M - 1$, the only integer $n$ with $|n| \le k$ and $M \mid n$ is $n = 0$, so $\sigma_k(\theta)$ is constant in $\theta$. Thus $\partial_\theta^2\Sigma_*(v; \theta) = O(v^M)$. This proves the statement for the multiplet trace.

*Doublets (revision 3).* Let $d_* = 2$. On the two-dimensional space $\mathrm{Ran}\,P_*$ the operator $H_M(v; \theta)$ has the eigenvalues $E_\pm$, so $\Sigma_* = E_+ + E_-$ and $T_* := \mathrm{Tr}(P_* H_M^2) = E_+^2 + E_-^2$. Hence $\mathcal{S}_* = (E_+ - E_-)^2 = 2T_* - \Sigma_*^2$.

*(a)* $T_*$ is real-analytic in $(v, \theta)$ for $|v| < r_M$, by the same Kato series. Since $H_M(v; \theta)^2 = H_{\mathrm{int}}^2 + v\bigl(H_{\mathrm{int}}V(\theta) + V(\theta)H_{\mathrm{int}}\bigr) + v^2 V(\theta)^2$ and the $v^m$ coefficient of $P_*$ contains exactly $m$ factors $V(\theta)$, the $v^k$ coefficient of $T_*$ is a sum of traces of products with exactly $k$ factors $V(\theta)$, hence a trigonometric polynomial of degree $\le k$. Kato's integral over the same contour gives $\mathcal{T}_{0,1}P_*(v; \theta)\mathcal{T}_{0,1}^{-1} = P_*(v; \theta - 2\pi/M)$, so $T_*$ is $2\pi/M$-periodic. The argument used for $\Sigma_*$ now shows that the $v^k$ coefficients of $T_*$ are constant in $\theta$ for $k \le M - 1$. The $v^k$ coefficient of $\Sigma_*^2$ is $\sum_{a + b = k}\sigma_a\sigma_b$, which is also of degree $\le k$ and constant for $k \le M - 1$. Hence the same holds for $s_k = 2\,[T_*]_k - [\Sigma_*^2]_k$. At $v = 0$ both levels equal $E_*$, so $s_0 = 0$.

*Uniform remainders.* Since $\|V(\theta)\|$ is bounded uniformly in $\theta$, the Kato series of $\Sigma_*$ and $T_*$ converge uniformly for complex $|v| \le \frac34 r_M$ and real $\theta$. Cauchy's estimate gives $\sup_\theta |s_k(\theta)| \le C(\frac34 r_M)^{-k}$, and Bernstein's inequality for trigonometric polynomials of degree $\le k$ gives $\sup_\theta |\partial_\theta^r s_k| \le k^r C(\frac34 r_M)^{-k}$. Hence, for $|v| \le v_M := r_M/2$, we can write $\mathcal{S}_* = A(v) + B(v; \theta)$ with the $\theta$-independent polynomial $A(v) := \sum_{k < M} s_k v^k$ and $\sup_\theta |\partial_\theta^r B| \le C_{M,r}|v|^M$ for all $r \ge 0$. In the same way, $\sup_\theta |\partial_\theta^r(\Sigma_* - \sigma_{<M}(v))| \le C_{M,r}|v|^M$ with $\sigma_{<M}(v) := \sum_{k<M}\sigma_k v^k$.

*(b)* Since $E_\pm = \frac12(\Sigma_* \pm \sqrt{\mathcal{S}_*})$, it remains to control the $\theta$-dependence of $\sqrt{\mathcal{S}_*}$.

Case $A \not\equiv 0$. Let $j$ be the smallest $k$ with $s_k \ne 0$. Then $\mathcal{S}_* = s_j v^j(1 + O(v))$ uniformly in $\theta$. Since $\mathcal{S}_* \ge 0$ for real $v$ of both signs, $j$ is even and $s_j > 0$. Also $j \ge 2$ (as $s_0 = 0$) and $j \le M - 2$ (as $M$ is even). After shrinking $v_M$, $\mathcal{S}_* \ge \frac12 s_j v^j > 0$ for $0 < |v| \le v_M$, so the levels are split and $\sqrt{\mathcal{S}_*}$ is real-analytic in $\theta$. Then
$$
\bigl|\sqrt{\mathcal{S}_*(v; \theta)} - \sqrt{\mathcal{S}_*(v; \theta')}\bigr| = \frac{|B(v; \theta) - B(v; \theta')|}{\sqrt{\mathcal{S}_*(v; \theta)} + \sqrt{\mathcal{S}_*(v; \theta')}} \le C|v|^{M - j/2}.
$$
For $r \ge 1$, by the Faà di Bruno formula each term of $\partial_\theta^r (A + B)^{1/2}$ is a constant times $(A + B)^{1/2 - m}\prod_{i=1}^m \partial_\theta^{r_i} B$ with $m \ge 1$ and $r_i \ge 1$, which is $O(|v|^{j/2 - jm + Mm})$. Because $M > j$, $j/2 - jm + Mm \ge M - j/2$. Since $j \le M - 2$, $M - j/2 \ge M/2 + 1$. Together with the bound on $\Sigma_*$ this proves (b) in this case.

Case $A \equiv 0$. Then $0 \le \mathcal{S}_* = B \le C|v|^M$, so $0 \le \sqrt{\mathcal{S}_*} \le C^{1/2}|v|^{M/2}$ and $|E_\pm(v; \theta) - E_\pm(v; \theta')| \le \frac12|\Sigma_*(v; \theta) - \Sigma_*(v; \theta')| + \frac12 C^{1/2}|v|^{M/2} = O(|v|^{M/2})$.

*(c)* If $A \not\equiv 0$, (c) is (b) with $r = 2$. If $A \equiv 0$, write $\mathcal{S}_* = v^M R(v; \theta)$ with $R$ real-analytic and $R(0; \theta) = s_M(\theta)$. If $s_M(0) > 0$, then $R \ge \frac12 s_M(0)$ on a neighbourhood $|v| \le v'$, $|\theta| \le \theta'$. There $\sqrt{R}$ is real-analytic with bounded $\theta$-derivatives, the levels are split near $\theta = 0$ for $v \ne 0$, and
$$
\partial_\theta^2 E_\pm(v; \theta)\big|_{\theta = 0} = \tfrac12\,\partial_\theta^2\Sigma_*(v; 0) \pm \tfrac12 |v|^{M/2}\,\partial_\theta^2\sqrt{R(v; \theta)}\big|_{\theta = 0} = O(|v|^{M/2}).
$$
If $s_M(0) = 0$, the value bound of (b) still holds, but no curvature bound follows. The function $\mathcal{S}(v; \theta) = v^M(2 - 2\cos M\theta) + v^{M+2}$ has every property of $\mathcal{S}_*$ used above (non-negative, real-analytic, $2\pi/M$-periodic, $v^k$ coefficients of degree $\le k$ and constant below $v^M$), yet $\partial_\theta^2\sqrt{\mathcal{S}}\,|_{\theta = 0} = M^2|v|^{M/2 - 1}$ (negative control N15). Whether this happens for $H_M$ is not decided here.

*Why the earlier argument is withdrawn.* The first version argued that a single level is $4\pi/M$-periodic, so its harmonics $1 \le |n| \le M/2 - 1$ vanish. That restricts which harmonics occur but not the order in $v$ at which they first appear: $v\cos(M\theta/2)$ is $4\pi/M$-periodic and depends on $\theta$ at order $v$ (negative control N14). The degree bound that excludes this holds for $\Sigma_*$ and $T_*$, not for a single level, whose Taylor coefficients need not be trigonometric polynomials at all. Exact Kato-series computations on $\mathbb{Z}_M$ ring models with the same flux periodicity ($M = 4, 6$; check P18) confirm (a) and show both cases: a split case with $j = 2$, and a case with $A \equiv 0$, $s_M(0) > 0$ and $s_M''(0) \ne 0$, where a single level depends on $\theta$ exactly from order $v^{M/2}$. $\square$

---

## 5. Theorem 4: Exact Finite-$M$ Resolution of the Non-Interacting Benchmark ($H_{\mathrm{int}} = 0$)

**Theorem 4.** *For the non-interacting Hamiltonian $H_M^{\mathrm{free}}(v) := H_{\mathrm{pot}}(v)$ ($H_{\mathrm{int}} = 0$), every even $M \ge 2$, and every $v > 0$:*

1. *In the unitary Bloch basis $d_{r,t}^\dagger = \frac{1}{\sqrt{M}}\sum_{s=0}^{M-1} e^{2\pi i s t/M} c_{r + M s}^\dagger$ ($(r, t) \in (\mathbb{Z}/M\mathbb{Z})^2$),*
   $$
   H_M^{\mathrm{free}}(v) = 2v\sum_{r,t=0}^{M-1}\!\left(\cos\frac{2\pi r}{M} + \cos\frac{2\pi t}{M}\right) d_{r,t}^\dagger d_{r,t}, \qquad
   F = -2v\sum_{r,t=0}^{M-1}\sin\!\left(\frac{2\pi r}{M}\right) d_{r,t}^\dagger d_{r,t},
   $$
   *so $[F, H_M^{\mathrm{free}}(v)] = 0$ and $P_\varepsilon F \psi = 0$ for every $\varepsilon > 0$ and every ground state $\psi$.*

2. *The zero-energy nested square Fermi shell $\mathcal{Z}_M := \{(r, t) \in (\mathbb{Z}/M\mathbb{Z})^2 : r + t \equiv M/2 \text{ or } r - t \equiv M/2 \pmod M\}$ has exact cardinality $Z_2 = 2$ and $Z_M = 2M - 2$ for all even $M \ge 4$. Consequently, the charge gap vanishes identically at every finite even size: $\Delta_M^{\mathrm{free}}(v) = 0$.*

3. *For every even $M \ge 2$, the exact ground-state energy density and $C_4$-averaged Drude weight are*
   $$
   e_M^{\mathrm{free}}(v) = -\frac{4v}{M^2}\left(\frac{2}{\sin^2(\pi/M)} - 1\right), \qquad
   A_M^{\mathrm{free}, C_4}(v) = \frac{2v}{M^2}\left(\frac{2}{\sin^2(\pi/M)} - 1\right).
   $$

4. *Every ground state $\psi \in \mathcal{G}_M^{\mathrm{free}}(v)$ satisfies $\bigl|A_M^{\mathrm{free}}(\varepsilon, \psi) - A_M^{\mathrm{free}, C_4}(v)\bigr| \le \frac{2v}{M}$ for all $\varepsilon > 0$, and hence (value stated in Remark 3 of #7224)*
   $$
   D^{\mathrm{free}}(v) = \frac{4}{\pi^2}\,v > 0.
   $$

### Proof of Theorem 4

*(1)* Writing $j = r + M s$ ($0 \le r, s < M$), $W(Q_1)_{k,j} = e^{2\pi i r/M}\delta_{k,j}$ and $W(Q_2)_{k,j} = \delta_{k, r + M(s+1 \bmod M)}$. Fourier transforming in $s$ diagonalizes both simultaneously with eigenvalues $e^{2\pi i r/M}$ and $e^{-2\pi i t/M}$, yielding the stated expressions for $H_M^{\mathrm{free}}(v)$ and $F$.

*(2)* Since $\cos\frac{2\pi r}{M} + \cos\frac{2\pi t}{M} = 2\cos\frac{\pi(r+t)}{M}\cos\frac{\pi(r-t)}{M}$, a state has $\epsilon(r,t) = 0$ iff $r + t \equiv M/2$ or $r - t \equiv M/2 \pmod M$. For $M = 2$, both congruences coincide ($r + t \equiv 1$), giving $Z_2 = 2$. For even $M \ge 4$, each congruence has $M$ solutions in $(\mathbb{Z}/M\mathbb{Z})^2$, and their intersection satisfies $2r \equiv M \equiv 0$, $2t \equiv 0$ with $r + t \equiv M/2$, which has exactly $2$ solutions: $(0, M/2)$ and $(M/2, 0)$. By inclusion–exclusion, $Z_M = 2M - 2$. Because $\epsilon(r + M/2, t + M/2) = -\epsilon(r, t)$, there are $(N - Z_M)/2$ strictly negative-energy orbitals and $Z_M \ge 2$ zero-energy orbitals. Thus filling $N/2 - 1$, $N/2$, or $N/2 + 1$ electrons all occupy the same negative-energy orbitals plus $(Z_M/2 - 1)$, $Z_M/2$, or $(Z_M/2 + 1)$ zero-energy orbitals, giving $E_M^{\mathrm{free}}(N/2 \pm 1) = E_M^{\mathrm{free}}(N/2)$ and $\Delta_M^{\mathrm{free}}(v) = 0$.

*(3)* Since the single-particle spectrum is symmetric around $0$,
$$
e_M^{\mathrm{free}}(v) = \frac{1}{N}\sum_{\epsilon(r,t)<0}\epsilon(r,t) = -\frac{v}{N}\sum_{r,t=0}^{M-1}\left|\cos\frac{2\pi r}{M} + \cos\frac{2\pi t}{M}\right| = -\frac{2v}{N}\sum_{r,t=0}^{M-1}\left|\cos\frac{\pi(r+t)}{M}\right|\left|\cos\frac{\pi(r-t)}{M}\right|.
$$
As $(r, t)$ runs over $(\mathbb{Z}/M\mathbb{Z})^2$, the map $(r, t) \mapsto (u, w) := (r + t \bmod M,\; r - t \bmod M)$ is $2$-to-$1$ onto the set of pairs $(u, w) \in (\mathbb{Z}/M\mathbb{Z})^2$ with $u \equiv w \pmod 2$ (its fibers are $\{(r, t), (r+M/2, t+M/2)\}$). Therefore,
$$
e_M^{\mathrm{free}}(v) = -\frac{4v}{M^2}\bigl(S_{\mathrm{even}}(M)^2 + S_{\mathrm{odd}}(M)^2\bigr), \qquad
S_{\mathrm{even/odd}}(M) := \sum_{\substack{0 \le u < M \\ u\text{ even/odd}}}\left|\cos\frac{\pi u}{M}\right|.
$$
By telescoping $\sum_{j=0}^{m-1}\cos(a + j h) = \frac{\sin(mh/2)}{\sin(h/2)}\cos(a + \frac{m-1}{2}h)$ with $h = 2\pi/M$:
- If $M \equiv 2 \pmod 4$, then $S_{\mathrm{even}}(M) = \csc(\pi/M)$ and $S_{\mathrm{odd}}(M) = \cot(\pi/M)$.
- If $M \equiv 0 \pmod 4$, then $S_{\mathrm{even}}(M) = \cot(\pi/M)$ and $S_{\mathrm{odd}}(M) = \csc(\pi/M)$.

In both cases, $S_{\mathrm{even}}(M)^2 + S_{\mathrm{odd}}(M)^2 = \csc^2(\pi/M) + \cot^2(\pi/M) = \frac{2}{\sin^2(\pi/M)} - 1$, proving the formula for $e_M^{\mathrm{free}}(v)$. Since $P_\varepsilon F\psi = 0$, $A_M^{\mathrm{free}}(\varepsilon, \psi) = \frac{1}{N}\langle\psi, K_1\psi\rangle$, and by $C_4$ symmetry its $C_4$-average is $-\frac{1}{2} e_M^{\mathrm{free}}(v) = \frac{2v}{M^2}\bigl(\frac{2}{\sin^2(\pi/M)} - 1\bigr)$.

*(4)* Every ground state $\psi \in \mathcal{G}_M^{\mathrm{free}}(v)$ occupies all negative-energy orbitals and $Z_M/2$ orbitals in $\mathcal{Z}_M$. Since $\sum_{(r,t)\in\mathcal{Z}_M}\cos\frac{2\pi r}{M} = 0$ (by $(r,t) \mapsto (r+M/2, t+M/2)$) and $|\cos\frac{2\pi r}{M}| \le 1$, the contribution of the $Z_M/2$ occupied zero-shell states to $\frac{1}{N}\langle\psi, K_1\psi\rangle$ has magnitude at most $\frac{1}{M^2}\cdot\frac{Z_M}{2}\cdot 2v \le \frac{2v}{M}$. As $M \to \infty$, $\frac{2}{M^2}\bigl(\frac{2}{\sin^2(\pi/M)} - 1\bigr) \to \frac{4}{\pi^2}$, hence $D^{\mathrm{free}}(v) = \frac{4}{\pi^2} v$. $\square$

---

## 6. Theorem 5: Exact Closed-Form Solution of the Interacting $M = 2$ ($N = 4$) Torus Model for All $v > 0$

At $M = 2$ ($N = 4$), by $C_4$ and reflection symmetries the $16$ folded Coulomb weights $\widetilde{V}_2(m, n)$ take exactly $6$ positive values:
$$
c_0 = \widetilde{V}_2(0,0), \quad v_{10} = \widetilde{V}_2(1,0), \quad v_{20} = \widetilde{V}_2(2,0), \quad v_{11} = \widetilde{V}_2(1,1), \quad v_{21} = \widetilde{V}_2(2,1), \quad v_{22} = \widetilde{V}_2(2,2),
$$
with strict Coulomb radial decay $v_{10} > v_{11} > v_{20} > v_{21} > v_{22} > c_0 > 0$.

**Theorem 5.** *For the exact interacting PC-90869 Hamiltonian $H_2(v)$ at $M = 2$ ($N = 4$, half filling $n = 2$, $\dim\mathcal{H}_2 = 6$) and every $v > 0$:*

1. *(Simultaneous diagonalizability.)* In the $6$-state Bloch Fock basis $\{d_{r_1,t_1}^\dagger d_{r_2,t_2}^\dagger |0\rangle\}$ ordered as
   $$
   \bigl\{(0,0)(0,1),\; (0,0)(1,0),\; (0,0)(1,1),\; (0,1)(1,0),\; (0,1)(1,1),\; (1,0)(1,1)\bigr\},
   $$
   both $H_{\mathrm{int}}$ and $H_{\mathrm{pot}}(v)$ are **diagonal**, with exact diagonal entries
   $$
   H_{\mathrm{int}} = \mathrm{diag}(E_a, E_a, E_b, E_b, E_a, E_a), \qquad
   H_{\mathrm{pot}}(v) = \mathrm{diag}(4v, 4v, 0, 0, -4v, -4v),
   $$
   where
   $$
   E_a = 4(c_0 + v_{10} + v_{20} + 2 v_{11} + v_{21}), \qquad
   E_b = 4(c_0 + 2 v_{10} + 2 v_{21} + v_{22}),
   $$
   and $E_b - E_a = 4(v_{10} + v_{21} + v_{22} - v_{20} - 2 v_{11}) > 0$.

2. *(Exact ground-state manifold and Drude weight.)* At $M = 2$, $\rho(Q_1) = \rho(-Q_1)$, so the current operator vanishes identically: $F \equiv 0$. For every $v > 0$, the half-filled ground-state manifold $\mathcal{G}_2(v)$ is $2$-fold degenerate, spanned by $\psi_5 = d_{0,1}^\dagger d_{1,1}^\dagger |0\rangle$ and $\psi_6 = d_{1,0}^\dagger d_{1,1}^\dagger |0\rangle$ with energy $E_2(2; v) = E_a - 4v$. For every $v > 0$ and every $\varepsilon > 0$,
   $$
   A_2(\varepsilon, \psi_5) = 0, \qquad A_2(\varepsilon, \psi_6) = v, \qquad \sup_{\psi \in \mathcal{G}_2(v)} |A_2(\varepsilon, \psi)| = v, \qquad A_2^{C_4}(\varepsilon) = \frac{v}{2},
   $$
   consistent with the order $v^{M/2} = v^1$ of Theorem 3(3)(b). Here the ground doublet stays degenerate at $\theta = 0$, which is the case where Theorem 3(3)(c) makes no curvature claim, so the value is computed directly.

3. *(Exact charge gap and exact sharpness of Theorem 2.)* For every $v > 0$, $E_2(1; v) = E_2(1; 0) - 4v$ and $E_2(3; v) = E_2(1; 0) + 8 c_0 - 4v$, where $E_2(1; 0) = c_0 + 4 v_{10} + 2 v_{20} + 4 v_{11} + 4 v_{21} + v_{22}$. Consequently, the charge gap is **independent of $v$**, strictly negative, and attains **exact equality** in Theorem 2 at $v = 0$:
   $$
   \Delta_2(v) = 2\bigl(c_0 + v_{22} - 2 v_{20} - 4 v_{11}\bigr) < 0,
   \qquad
   \Delta_2(0) = 2 E_2(1; 0) - 8 e_2(0) + 8 c_0.
   $$

### Proof of Theorem 5

Direct computation in the Bloch basis $U_1$ ($d_{r,t}^\dagger = \frac{1}{\sqrt{2}}(c_r^\dagger + (-1)^t c_{r+2}^\dagger)$) over the exact cyclotomic field $\mathbb{Q}(\zeta_8) = \mathbb{Q}[\sqrt{2}, i]$ shows that each $C_4$-orbit sum $\sum_{(m,n)\in\mathcal{O}} \rho(m,n)\rho(m,n)^\dagger$ is strictly diagonal on $\mathcal{H}_2$:
- $\mathcal{O}_{00}$: $\mathrm{diag}(4, 4, 4, 4, 4, 4)$,
- $\mathcal{O}_{10}$: $\mathrm{diag}(4, 4, 8, 8, 4, 4)$,
- $\mathcal{O}_{20}$: $\mathrm{diag}(4, 4, 0, 0, 4, 4)$,
- $\mathcal{O}_{11}$: $\mathrm{diag}(8, 8, 0, 0, 8, 8)$,
- $\mathcal{O}_{21}$: $\mathrm{diag}(4, 4, 8, 8, 4, 4)$,
- $\mathcal{O}_{22}$: $\mathrm{diag}(0, 0, 4, 4, 0, 0)$.

(Notice that on every state the sum of the five nonzero orbits is $4 + 4 + 8 + 4 + 0 = 8 + 0 + 0 + 8 + 4 = 20 = (4+1)\cdot 2\cdot 2$, matching Theorem 1(2).) Summing with the weights gives $E_a$ and $E_b$. For the actual $M = 2$ Coulomb weights ($v_{10} \approx 0.04550$, $v_{11} \approx 0.01468$, $v_{20} \approx 0.00431$, $v_{21} \approx 0.00176$, $v_{22} \approx 0.000263$, $c_0 \approx 3.5\times 10^{-7}$), $v_{10} > v_{20} + 2 v_{11}$ so $E_b > E_a$. Since $W(-2,0) = C^{-2} = C^2 = W(2,0)$, $\rho(-Q_1) = \rho(Q_1)$ and $F = iv[\rho(Q_1)-\rho(-Q_1)] \equiv 0$. On $\psi_5$, $K_1 = -2v\rho(2,0)$ has eigenvalue $-2v(1 + (-1)) = 0$; on $\psi_6$, $K_1$ has eigenvalue $-2v((-1) + (-1)) = 4v$, so $A_2(\varepsilon, \psi_5) = 0$ and $A_2(\varepsilon, \psi_6) = 4v/4 = v$.

On $\mathcal{H}_1$, $H_{\mathrm{int}} = E_2(1; 0)\,I$ and $\min H_{\mathrm{pot}}(v) = -4v$ (on $d_{1,1}^\dagger |0\rangle$), so $E_2(1; v) = E_2(1; 0) - 4v$. By Theorem 1(4), $E_2(3; v) = E_2(1; v) + 8 c_0$. Subtracting $2 E_2(2; v) = 2 E_a - 8v$ cancels $-8v$, $v_{10}$, and $v_{21}$, leaving $\Delta_2(v) = 2(c_0 + v_{22} - 2 v_{20} - 4 v_{11})$. Since $v_{11} > v_{20} > v_{22} > c_0 > 0$, $c_0 + v_{22} < 2 v_{20} < 2 v_{20} + 4 v_{11}$, so $\Delta_2(v) < 0$. Finally, $2 E_2(1; 0) - 8(E_a/4) + 8 c_0 = 2(E_2(1;0) - E_a) + 8 c_0 = \Delta_2(0)$, proving exact equality in Theorem 2. All identities are verified in exact $\mathbb{Q}(\zeta_8)$ arithmetic in `verify_certificate.py` (`P7`–`P8`). $\square$

---

## 7. What Remains Open for the Main Task

The five theorems above establish the exact algebraic, symmetry, sum-rule, perturbative-periodicity, non-interacting, and $M = 2$ foundations of **PC-90869**, but the **Main Task** remains **OPEN**. Specifically, proving (a) and (b) for all $v \in (0, v_0)$ requires two genuinely non-perturbative thermodynamic-limit controls that remain open:

1. **Thermodynamic compressibility (condition (a))**: Showing $\lim_{M\to\infty}\Delta_M(v) = 0$ for small $v > 0$ (and even at $v = 0$) requires ruling out a gapped paired/charge-ordered state and controlling $2(E_M(N/2-1; v) - E_M(N/2; v)) \to 0$ beyond our $O(1)$ upper bound in Theorem 2.
2. **Non-perturbative thermodynamic Drude weight (condition (b))**: By Theorem 3(1)–(3), $D(v) = 0$ requires controlling both the finite-size Kohn curvature $\frac{1}{N}\langle\psi, H_{\mathrm{eff}}^{(2)}\psi\rangle$ and the low-frequency optical spectral weight $\frac{2}{N}\int_{(0,\varepsilon)}\frac{d\mu_\psi(\omega)}{\omega}$ in the ordered limit $M \to \infty$ first, then $\varepsilon \to 0^+$, at fixed $v > 0$. Theorem 3(3) shows why fixed-$M$ perturbation theory in $v$ cannot decide this limit, while Theorem 3(2) shows that finite static susceptibility $\chi_Q < \infty$ already forces the diamagnetic f-sum rule to be $O(v^2)$ rather than $\Theta(v)$.
