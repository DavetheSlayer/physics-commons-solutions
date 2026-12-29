# Structural, Symmetry, Spectral, and Odd-Body Reduction Results for the Particle-Hole-Symmetric Half-Filled Landau Level (PC-90865)

*Revision 2 (2026-12-28): adds Section 1.1 (credit to the problem statement #7210), replaces the former Theorem 4(2) "complete collapse of Milestone 2 at k = 3 to k = 2" by a finite-N operator identity with the corrected (antisymmetric) kernel condition, and adjusts Corollary 6. See `REVISIONS.md`.*

## 1. Scope and Problem Statement

We study the exact square-torus lowest-Landau-level (LLL) model of Physics Commons problem **PC-90865** (Issue `#7210`). Lengths are in units of the magnetic length $\ell_B = 1$. Let $N_e \in 2\mathbb{Z}_{>0}$ be an even positive integer, $N = 2N_e$, and $L > 0$ with $L^2 = 2\pi N$. The single-particle Hilbert space has $N$ orbitals with canonical fermion operators $c_j, c_j^\dagger$ ($j \in \mathbb{Z}/N\mathbb{Z}$), and the half-filled many-body space is $\mathcal{H}_{N_e} = \bigwedge^{N_e}\mathbb{C}^N$ of dimension $\binom{2N_e}{N_e}$.

For $(m,n) \in \mathbb{Z}^2$ and $q = \frac{2\pi}{L}(m,n)$, the Girvin--MacDonald--Platzman (GMP) projected density operator is
$$
\rho(q) = \sum_{j=0}^{N-1} e^{i\pi mn/N}\, e^{2\pi i mj/N}\, c^\dagger_{j+n} c_j.
$$
Let $\mathcal{Q}_N = \{\frac{2\pi}{L}(m,n) : (m,n) \in \mathbb{Z}^2 \setminus (N\mathbb{Z})^2\}$. An *admissible interaction* is $V(q) = 2\pi\lambda/|q| + g(|q|)$ with $\lambda \ge 0$ and $g : [0,\infty) \to \mathbb{R}$ continuous and polynomially bounded, independent of $N$. The Hamiltonian on $\mathcal{H}_{N_e}$ is
$$
H_{N_e}(V) = \frac{1}{2L^2} \sum_{q \in \mathcal{Q}_N} V(q)\, e^{-|q|^2/2}\, \rho(q)\rho(-q).
$$
Particle-hole conjugation $\Theta$ is the antiunitary operator on Fock space with $\Theta c_j \Theta^{-1} = c_j^\dagger$, $\Theta c_j^\dagger \Theta^{-1} = c_j$, and $\Theta |0\rangle = c_0^\dagger c_1^\dagger \cdots c_{N-1}^\dagger |0\rangle =: |\mathrm{full}\rangle$. Smeared density fluctuations for real $f \in C_c^\infty(\mathbb{R}^2)$ are
$$
\delta n(f) = \frac{1}{L^2} \sum_{q \in \mathcal{Q}_N} \hat f(q)\, e^{-|q|^2/4}\, \rho(q), \qquad \Theta\,\delta n(f)\,\Theta^{-1} = -\delta n(f).
$$
Conditions **(G)** (Gapped with uniform gap $\Delta > 0$, fixed degeneracy $D \ge 1$, and splitting $\epsilon_{N_e} \to 0$ over all sufficiently large even $N_e$) and **(S)** (Symmetric: $\lim_{N_e \to \infty} \sup_{\psi \in \mathcal{G}_{N_e}, \|\psi\|=1} |\langle\psi, X\psi\rangle - (-1)^k \langle\psi, X^\dagger\psi\rangle| = 0$ for all $k \ge 1$ and $X = \delta n(f_1)\cdots\delta n(f_k)$) are taken verbatim from PC-90865.

**Scope.** We do **not** resolve the full PC-90865 problem (whether (G) and (S) are mutually incompatible for every admissible $V$ as $N_e \to \infty$). We prove five theorems directly on the exact finite-torus model $H_{N_e}(V)$ (and, for Theorem 4, on finite-$N$ Milestone 2 operators), plus a conditional reduction (Corollary 6) that isolates the remaining spectral-gap question. Theorems 1, 2(1), 3, 4 and 5 are finite-$N_e$ identities; Theorem 2(2) is an asymptotic statement that assumes (G) with a specified sector pattern. Several ingredients are already in the problem statement #7210; Section 1.1 states exactly what is taken from it and what is added here. The finite-dimensional algebraic identities are checked in exact rational/cyclotomic arithmetic over $\mathbb{Q}$ and $\mathbb{Q}(\zeta_{16})$ in `verify_certificate.py` on $N_e = 2$ and $N_e = 4$ (and $N_e \le 12$ for the character formula); these checks support, but do not replace, the general-$N_e$ proofs.

### 1.1 Credit to the problem statement (#7210) and what is new here

The problem statement #7210 (Remarks 1 and 3, marked there as short derivations of the proposer) already contains the following, which we use and do not claim:
- **Remark 3 of #7210:** the relations $T_1 T_2 = -T_2 T_1$, $\Theta^2 = (-1)^{N_e}$ and $\Theta T_a \Theta^{-1} = -T_a$ ($a = 1,2$); the consequence that for even $N_e$ every level in the sector $(T_1^2, T_2^2) = (1,1)$ has degeneracy divisible by four; that a twofold degeneracy is allowed in the three sectors $(1,-1)$, $(-1,1)$, $(-1,-1)$; and that this leaves room for $D = 6$. In particular, that every level has even multiplicity (so odd $D$, including $D = 1$, is excluded) is an immediate consequence of $T_1 T_2 = -T_2 T_1$ as stated there. Theorem 1 restates these facts with proofs for completeness.
- **Remark 1 of #7210:** if $\Theta\psi$ is proportional to $\psi$, then $\langle X\rangle = (-1)^k \langle X^\dagger\rangle$ exactly. This is precisely the diagonal step in the proof of Theorem 2(2).
- **Milestone 1 paragraph of #7210** (citing Peterson-Park-Das Sarma 2008 and Hutzel et al. 2019): up to a positive factor and one-body terms, $V_1 = 1$, $V_3 = 1/3$ is the sum of the three-body interaction whose exact ground state is the Moore-Read state and its particle-hole conjugate.

What goes beyond #7210 in this submission:
- Theorem 1: the relations involving the rotation $R$ and inversion $\mathcal{I}$ ($R\Theta = (-1)^{N_e/2} i\,\Theta R$, $\mathcal{I}\Theta = -\Theta\mathcal{I}$, $R$ pairing $X$ with $Y$), the character formula $\mathrm{Tr}(T_1^{2r}T_2^{2s}) = (-1)^d\binom{2d}{d}$ and the closed-form sector-dimension formula, the divisibility by $4$ in $X \oplus Y$ and by $8$ on non-TRIM $R$-orbits, and the consequences that $D \equiv 2 \pmod 4$ needs an odd number of 2-dimensional irreps in $M$ and that $D = 2$ forces $\mathcal{G}_{N_e} \subset \mathcal{H}_{N_e}(M)$.
- Theorem 2: the reformulation of (S) through the Hermitian $\Theta$-odd operator $B_X$ (a routine restatement), and the off-diagonal decay bound which, combined with the diagonal step of Remark 1, gives (S) for ground-state spaces with multiplicity at most $2$ in each of $X, Y, M$.
- Theorem 3 (exact finite-torus Fierz identity and even-pseudopotential collapse; this is an exact torus form of the standard fact that only odd relative angular momenta act on spin-polarized fermion pairs), Theorem 4 (odd-body cancellation and the finite-$N$ pair-operator identity at $p = 3$), Theorem 5 ($N_e = 2$ spectrum), and Corollary 6.

---

## 2. Theorem 1: Exact Square-Torus Symmetry Group, Character Formula, and Multiplicity Selection Rules

Define on $\mathcal{H}_{N_e}$ the unitary magnetic translations $T_1 = e^{2\pi i \sum_{j=0}^{N-1} j c_j^\dagger c_j / N}$ and $T_2$ ($T_2 c_j^\dagger T_2^{-1} = c_{j+1}^\dagger$, $T_2|0\rangle = |0\rangle$), spatial inversion $\mathcal{I}$ ($\mathcal{I} c_j^\dagger \mathcal{I}^{-1} = c_{-j}^\dagger$, $\mathcal{I}|0\rangle = |0\rangle$), and the $C_4$ discrete Fourier rotation $R$ ($R c_j^\dagger R^{-1} = N^{-1/2} \sum_{k=0}^{N-1} e^{2\pi i jk/N} c_k^\dagger$, $R|0\rangle = |0\rangle$).

**Theorem 1.** *For every even $N_e \ge 2$ ($N = 2N_e$) and every admissible interaction $V$ (and every $C_4$- and $\Theta$-invariant Milestone 2 Hamiltonian):*
1. *(Exact symmetry algebra).* All five operators $T_1, T_2, \mathcal{I}, R, \Theta$ commute with $H_{N_e}(V)$ and satisfy on $\mathcal{H}_{N_e}$:
   $$
   T_1 T_2 = -T_2 T_1, \qquad T_1^N = T_2^N = I, \qquad \Theta^2 = +I, \qquad \Theta T_a \Theta^{-1} = -T_a \; (a=1,2),
   $$
   $$
   R^2 = \mathcal{I}, \qquad \mathcal{I}^2 = I, \qquad R T_1 R^{-1} = T_2^{-1}, \qquad R T_2 R^{-1} = T_1,
   $$
   $$
   R\Theta = (-1)^{N_e/2} i\, \Theta R, \qquad \mathcal{I}\Theta = -\Theta\mathcal{I}.
   $$
2. *(Exact character and sector-dimension formulas).* The central pair $(T_1^2, T_2^2)$ decomposes $\mathcal{H}_{N_e} = \bigoplus_{(k_1,k_2) \in (\mathbb{Z}/N_e\mathbb{Z})^2} \mathcal{H}_{N_e}(k_1,k_2)$ into joint eigenspaces with eigenvalues $(e^{2\pi i k_1/N_e}, e^{2\pi i k_2/N_e})$. For all $(r,s) \in (\mathbb{Z}/N_e\mathbb{Z})^2$,
   $$
   \mathrm{Tr}_{\mathcal{H}_{N_e}}\bigl(T_1^{2r} T_2^{2s}\bigr) = (-1)^d \binom{2d}{d}, \qquad d = \gcd(r, s, N_e),
   $$
   and hence, by Möbius inversion,
   $$
   \dim \mathcal{H}_{N_e}(k_1, k_2) = \frac{1}{N_e^2} \sum_{d \mid N_e} (-1)^d \binom{2d}{d} \sum_{q \mid \gcd(k_1, k_2, N_e/d)} \mu\!\left(\frac{N_e}{dq}\right) q^2.
   $$
   In particular, $\dim \mathcal{H}_{N_e}(0,0) = \frac{1}{N_e^2} \sum_{d \mid N_e} (-1)^d \binom{2d}{d} J_2(N_e/d)$ (where $J_2$ is the Jordan totient function), and the three non-$\Gamma$ TRIM sectors $X = (0, N_e/2)$, $Y = (N_e/2, 0)$, and $M = (N_e/2, N_e/2)$ have equal dimension: $\dim X = \dim Y = \dim M$.
3. *(Exact multiplicity selection rules and consequences for (G)).* Every eigenspace of $H_{N_e}(V)$ has multiplicity:
   - divisible by **$4$** in $\Gamma = (0,0)$ (where $(T_1^2, T_2^2) = (1,1)$);
   - divisible by **$2$** in $M = (N_e/2, N_e/2)$ (where $(T_1^2, T_2^2) = (-1,-1)$);
   - identical in $X = (0, N_e/2)$ and $Y = (N_e/2, 0)$ (paired unitarily by $R$), hence combined multiplicity divisible by **$4$** in $X \oplus Y$;
   - divisible by **$8$** in the $R$-orbit of every non-TRIM sector $(k_1, k_2) \notin \{0, N_e/2\}^2$.

   Consequently, for **every** admissible $V$ satisfying (G): (i) the ground-state degeneracy $D$ must be **even** (in particular $D = 1$ is strictly impossible); (ii) $D \equiv 2 \pmod 4$ (including $D = 2$ and the PH-Pfaffian value $D = 6$) requires an odd number of $2$-dimensional irreps in the $M$-sector $(-1,-1)$; and (iii) $D = 2$ forces $\mathcal{G}_{N_e} \subset \mathcal{H}_{N_e}(N_e/2, N_e/2)$ for all sufficiently large even $N_e$.

*Credit.* The relations $T_1T_2 = -T_2T_1$, $\Theta^2 = +I$ (even $N_e$), $\Theta T_a\Theta^{-1} = -T_a$, the fourfold degeneracy in $\Gamma$, the allowed twofold levels in $X, Y, M$, the evenness of every multiplicity and the room for $D = 6$ are Remark 3 of #7210 (Section 1.1). New here are the statements involving $R$ and $\mathcal{I}$, item (2), the divisibility by $4$ in $X \oplus Y$ and by $8$ on non-TRIM orbits, and consequences (ii)-(iii) of item (3).

*Proof.*
**(1)** Direct conjugation of $c_j^\dagger$ gives $T_1 T_2 c_j^\dagger (T_1 T_2)^{-1} = e^{2\pi i(j+1)/N} c_{j+1}^\dagger = e^{2\pi i/N} T_2 T_1 c_j^\dagger (T_2 T_1)^{-1}$, so on $\mathcal{H}_{N_e}$ we get $T_1 T_2 = e^{2\pi i N_e/N} T_2 T_1 = -T_2 T_1$. On Fock space, $\Theta^2|0\rangle = c_0 \cdots c_{N-1} c_0^\dagger \cdots c_{N-1}^\dagger |0\rangle = (-1)^{N(N-1)/2}|0\rangle = (-1)^{N_e}|0\rangle = +|0\rangle$ for even $N_e$, so $\Theta^2 = +I$. Antiunitarity gives $\Theta T_1 \Theta^{-1} = e^{-2\pi i \sum_{j=0}^{N-1} j (1 - c_j^\dagger c_j)/N} = e^{-i\pi(N-1)} T_1 = -T_1$. For $T_2$, $T_2|\mathrm{full}\rangle = (-1)^{N-1}|\mathrm{full}\rangle = -|\mathrm{full}\rangle$ while $(\Theta T_2 \Theta^{-1})|\mathrm{full}\rangle = \Theta T_2|0\rangle = +|\mathrm{full}\rangle$, and both act identically on $c_j^\dagger$, hence $\Theta T_2 \Theta^{-1} = -T_2$.

For $R$, the single-particle unitary DFT matrix $F_{kj} = N^{-1/2} e^{2\pi i jk/N}$ satisfies $(F^2)_{kj} = \delta_{k, -j \bmod N}$, so $R^2 = \mathcal{I}$, $\mathcal{I}^2 = I$, $R T_1 R^{-1} = T_2^{-1}$, $R T_2 R^{-1} = T_1$, and $R\rho(m,n)R^{-1} = \rho(-n, m)$, whence $[H_{N_e}(V), R] = [H_{N_e}(V), \mathcal{I}] = 0$. On $|\mathrm{full}\rangle$, $R|\mathrm{full}\rangle = \det(F_N) |\mathrm{full}\rangle$. By Schur's theorem for the unitary DFT of order $N = 4m$ ($m = N_e/2$), the eigenvalues $1, -1, i, -i$ of $F_{4m}$ (with $+2\pi i jk/N$ convention) have multiplicities $(m+1, m, m, m-1)$, giving
$$
\det(F_{4m}) = 1^{m+1} (-1)^m i^m (-i)^{m-1} = (-1)^m i = (-1)^{N_e/2} i.
$$
Comparing $R\Theta$ and $\Theta R$ on $c_{j_1}^\dagger \cdots c_{j_{N_e}}^\dagger |0\rangle$ (using $\Theta c_j^\dagger \Theta^{-1} = c_j$ and antiunitarity on $F_{kj}$ so $\Theta R c_j^\dagger R^{-1} \Theta^{-1} = N^{-1/2}\sum_k e^{-2\pi i jk/N} c_k = R c_j R^{-1}$) yields $R\Theta = \det(F_N)\,\Theta R = (-1)^{N_e/2} i\,\Theta R$. Squaring gives $\mathcal{I}\Theta = R^2\Theta = ((-1)^{N_e/2} i)^2 \Theta R^2 = -\Theta\mathcal{I}$.

**(2)** On the single-particle space $\mathbb{C}^{2N_e}$, $U = t_1^{2r} t_2^{2s}$ acts as $t_1^{2r}|j\rangle = e^{2\pi i r j/N_e}|j\rangle$ and $t_2^{2s}|j\rangle = |j + 2s \bmod 2N_e\rangle$. Thus $t_2^{2s}$ decomposes $\mathbb{Z}/2N_e\mathbb{Z}$ into $2g$ disjoint cycles of length $\ell = N_e/g$, where $g = \gcd(s, N_e)$, starting at $j_0 = 0, 1, \dots, 2g-1$. The product of $t_1^{2r}$ eigenvalues around the cycle starting at $j_0$ is
$$
\prod_{t=0}^{\ell-1} e^{2\pi i r (j_0 + 2ts)/N_e} = e^{2\pi i r j_0 / g} \, e^{2\pi i r (s/g)(\ell-1)} = e^{2\pi i r j_0 / g},
$$
because $s/g$ and $\ell - 1$ are integers. Letting $d = \gcd(r, g) = \gcd(r, s, N_e)$ and $m = g/d$, as $j_0$ runs over $0, \dots, 2g-1$, the values $e^{2\pi i r j_0 / g}$ cover the $m$-th roots of unity each $2d$ times. Multiplying the cycle determinants $1 + (-1)^{\ell-1} \zeta z^\ell$ over all $m$-th roots of unity $\zeta$ gives $1 - (-1)^{\ell m} z^{\ell m} = 1 - (-1)^{N_e/d} z^{N_e/d}$. Hence
$$
\det(I_{2N_e} + z U) = \bigl(1 - (-1)^{N_e/d} z^{N_e/d}\bigr)^{2d}.
$$
Extracting $[z^{N_e}]$ gives $\mathrm{Tr}_{\mathcal{H}_{N_e}}(T_1^{2r} T_2^{2s}) = \binom{2d}{d} (-(-1)^{N_e/d})^d = (-1)^d (-1)^{N_e} \binom{2d}{d} = (-1)^d \binom{2d}{d}$ since $N_e$ is even. Fourier inversion over $(\mathbb{Z}/N_e\mathbb{Z})^2$ and Möbius inversion on $\gcd(r,s,N_e)=d$ immediately yield the stated closed-form dimension formula, and $\gcd(0, N_e/2, N_e/d) = \gcd(N_e/2, 0, N_e/d) = \gcd(N_e/2, N_e/2, N_e/d)$ implies $\dim X = \dim Y = \dim M$.

**(3)** In every sector $(k_1, k_2)$, $T_1 T_2 = -T_2 T_1$ forces every irrep of $\langle T_1, T_2 \rangle$ to have dimension $2$.
- In $\Gamma = (0,0)$, $T_1^2 = T_2^2 = I$. Let $V_{+1} = \ker(T_1 - I) \cap E_\lambda(\Gamma)$ for any eigenspace $E_\lambda(\Gamma)$ of $H_{N_e}(V)$. Since $T_2$ and $\Theta$ both anticommute with $T_1$, the antiunitary operator $K_2 := T_2 \Theta$ commutes with $T_1$ and preserves $V_{+1}$. Moreover,
  $$
  K_2^2 = T_2 (\Theta T_2 \Theta^{-1}) \Theta^2 = T_2 (-T_2) (+I) = -T_2^2 = -I \quad \text{on } V_{+1}.
  $$
  By Kramers' theorem, $\dim V_{+1}$ is even, and since $T_2 : V_{+1} \xrightarrow{\sim} V_{-1}$ is unitary, $\dim E_\lambda(\Gamma) = 2 \dim V_{+1} \in 4\mathbb{Z}_{\ge 0}$.
- In $M = (N_e/2, N_e/2)$, $\langle T_1, T_2 \rangle$ forces $\dim E_\lambda(M) \in 2\mathbb{Z}_{\ge 0}$.
- On $X = (0, N_e/2)$ and $Y = (N_e/2, 0)$, $R T_1^2 R^{-1} = T_2^{-2}$ and $R T_2^2 R^{-1} = T_1^2$, so $R$ maps $E_\lambda(X) \xrightarrow{\sim} E_\lambda(Y)$ unitarily, giving $\dim E_\lambda(X) = \dim E_\lambda(Y) \in 2\mathbb{Z}_{\ge 0}$ and $\dim(E_\lambda(X) \oplus E_\lambda(Y)) \in 4\mathbb{Z}_{\ge 0}$.
- For any non-TRIM $(k_1, k_2) \notin \{0, N_e/2\}^2$, the $R$-action $(k_1, k_2) \mapsto (-k_2, k_1) \mapsto (-k_1, -k_2) \mapsto (k_2, -k_1) \pmod{N_e}$ has stabilizer $\{1\}$ (if $(k_1, k_2) \equiv (-k_1, -k_2)$, then $2k_1 \equiv 2k_2 \equiv 0 \pmod{N_e}$, which is TRIM), so the orbit has size $4$, and each sector has multiplicity $\in 2\mathbb{Z}_{\ge 0}$, yielding multiplicity $\in 8\mathbb{Z}_{\ge 0}$.
Since every eigenspace of $H_{N_e}(V)$ contributes a multiple of $4$ (from $\Gamma$, $X \oplus Y$, or non-TRIM) or a multiple of $2$ (from $M$), the total dimension $D = \dim \mathcal{G}_{N_e}$ of any gapped ground-state manifold must be even, $D \equiv 2 \pmod 4$ requires an odd number of 2D irreps in $M$, and $D = 2$ forces $\mathcal{G}_{N_e} \subset \mathcal{H}_{N_e}(N_e/2, N_e/2)$. $\square$

---

## 3. Theorem 2: Operator-Norm Characterization of (S) and Automatic Satisfaction of (S) on Minimal Non-$\Gamma$ TRIM Multiplets

For any $k \ge 1$ and real $f_1, \dots, f_k \in C_c^\infty(\mathbb{R}^2)$, set $X = \delta n(f_1) \cdots \delta n(f_k)$ and define the Hermitian operator
$$
B_X := \frac{i^{k-1}}{2}\bigl(X - (-1)^k X^\dagger\bigr).
$$

**Theorem 2.**
1. *(Exact equivalence and spectral reflection).* For every $k \ge 1$ and all real $f_1, \dots, f_k \in C_c^\infty(\mathbb{R}^2)$, $B_X^\dagger = B_X$ and $\Theta B_X \Theta^{-1} = -B_X$. For every unit vector $\psi \in \mathcal{H}_{N_e}$,
   $$
   \bigl|\langle\psi, X\psi\rangle - (-1)^k \langle\psi, X^\dagger\psi\rangle\bigr| = 2\,|\langle\psi, B_X\psi\rangle|.
   $$
   Consequently, Condition (S) holds if and only if
   $$
   \lim_{N_e \to \infty} \| P_{\mathcal{G}_{N_e}} B_X P_{\mathcal{G}_{N_e}} \|_{\mathrm{op}} = 0 \qquad \forall\, k \ge 1,\; \forall\, f_1, \dots, f_k \in C_c^\infty(\mathbb{R}^2; \mathbb{R}),
   $$
   where $P_{\mathcal{G}_{N_e}}$ is the orthogonal projector onto $\mathcal{G}_{N_e}$. Moreover, on every $\Theta$-invariant subspace $\mathcal{G} \subset \mathcal{H}_{N_e}$, the spectrum of $P_{\mathcal{G}} B_X P_{\mathcal{G}}$ is symmetric under $\lambda \mapsto -\lambda$ and $\mathrm{Tr}_{\mathcal{G}}(B_X) = 0$.
2. *(Automatic Condition (S) on minimal non-$\Gamma$ TRIM multiplets).* Suppose $V$ (or a Milestone 2 Hamiltonian) satisfies (G) such that, for all sufficiently large even $N_e$, the ground-state subspace $\mathcal{G}_{N_e}$ is supported inside the three non-$\Gamma$ TRIM sectors $X, Y, M$ with multiplicity at most $2$ in each sector (i.e., $D \in \{2, 4, 6}$, including the $D = 6$ PH-Pfaffian sector pattern $2_X \oplus 2_Y \oplus 2_M$). Then **Condition (S) holds automatically**, with explicit super-polynomial (exponential in $N_e$) convergence: for every $k \ge 1$ and $f_1, \dots, f_k \in C_c^\infty(\mathbb{R}^2; \mathbb{R})$, there exists $C(f_1, \dots, f_k) > 0$ independent of $N_e$ such that
   $$
   \| P_{\mathcal{G}_{N_e}} B_X P_{\mathcal{G}_{N_e}} \|_{\mathrm{op}} \le C(f_1, \dots, f_k)\, N_e^k\, e^{-\pi N_e / (16 k^2)} \xrightarrow{N_e \to \infty} 0.
   $$

*Proof.*
**(1)** Since $\delta n(f_r)^\dagger = \delta n(f_r)$ and $\Theta \delta n(f_r) \Theta^{-1} = -\delta n(f_r)$, we have $\Theta X \Theta^{-1} = (-1)^k X$ and $\Theta X^\dagger \Theta^{-1} = (-1)^k X^\dagger$. Checking $k$ odd ($i^{k-1} \in \{\pm 1\}$, $B_X = \pm\frac{1}{2}(X + X^\dagger)$) and $k$ even ($i^{k-1} \in \{\pm i\}$, $B_X = \pm\frac{i}{2}(X - X^\dagger)$) shows $B_X^\dagger = B_X$ and $\Theta B_X \Theta^{-1} = -B_X$ in both parities. Since $P_{\mathcal{G}} B_X P_{\mathcal{G}}$ is Hermitian, its numerical radius $\sup_{\psi \in \mathcal{G}, \|\psi\|=1} |\langle\psi, B_X\psi\rangle|$ equals its operator norm $\|P_{\mathcal{G}} B_X P_{\mathcal{G}}\|_{\mathrm{op}}$, and $\Theta (P_{\mathcal{G}} B_X P_{\mathcal{G}}) \Theta^{-1} = -P_{\mathcal{G}} B_X P_{\mathcal{G}}$ pairs every eigenvalue $\lambda$ with $-\lambda$.

**(2)** Choose an orthonormal basis of $\mathcal{G}_{N_e}$ (of size $D \le 6$) adapted to the three sectors as follows:
- in $M = (-1,-1)$ (if present, dim $2$): eigenstates $|\psi_{M,+}\rangle, |\psi_{M,-}\rangle$ of $T_1$ with eigenvalues $+i, -i$;
- in $Y = (-1, 1)$ (if present, dim $2$): eigenstates $|\psi_{Y,+}\rangle, |\psi_{Y,-}\rangle$ of $T_1$ with eigenvalues $+i, -i$;
- in $X = (1, -1)$ (if present, dim $2$): eigenstates $|\psi_{X,+}\rangle, |\psi_{X,-}\rangle$ of $T_2$ with eigenvalues $+i, -i$.

*Diagonal elements vanish identically (Remark 1 of #7210):* The identity used here, $\langle X\rangle = (-1)^k\langle X^\dagger\rangle$ whenever $\Theta\psi \propto \psi$, is Remark 1 of the problem statement; we only check that the adapted basis vectors satisfy $\Theta u \propto u$. For $u \in \{|\psi_{M,\pm}\rangle, |\psi_{Y,\pm}\rangle\}$ with $T_1 u = \pm i u$, antiunitarity of $\Theta$ and $\Theta T_1 \Theta^{-1} = -T_1$ give
$$
T_1 (\Theta u) = -\Theta T_1 u = -\Theta(\pm i u) = \pm i (\Theta u).
$$
Since $\mathcal{G}_{N_e}$ is $\Theta$-invariant and the $(\pm i)$-eigenspace of $T_1$ inside each $2$-dimensional sector is $1$-dimensional, $\Theta u = e^{i\alpha} u$ for some phase $e^{i\alpha}$. Therefore $\langle u, B_X u \rangle = \langle \Theta u, \Theta B_X u \rangle^* = \langle u, (-B_X) u \rangle = -\langle u, B_X u \rangle = 0$ **identically at every finite $N_e$**. The exact same argument with $T_2$ shows $\langle u, B_X u \rangle = 0$ identically for $u = |\psi_{X,\pm}\rangle$.

*Off-diagonal elements decay exponentially in $N_e$ (new here):* Let $u \neq v$ be two distinct basis vectors above, and consider any monomial $P = \rho(q_1)\cdots\rho(q_k)$ with $q_r = \frac{2\pi}{L}(m_r, n_r) \in \mathcal{Q}_N$. Recall $T_1 \rho(q) T_1^{-1} = e^{2\pi i n / N} \rho(q)$ and $T_2 \rho(q) T_2^{-1} = e^{-2\pi i m / N} \rho(q)$.
- If $u, v$ lie in the same sector (say $T_1 u = +i u$, $T_1 v = -i v$), then $\langle u, P v \rangle = -e^{2\pi i (\sum_r n_r)/N} \langle u, P v \rangle$, which vanishes unless $\sum_{r=1}^k n_r \equiv N_e \pmod{2N_e}$, implying $\sum_r |n_r| \ge N_e$ and hence $\max_r |n_r| \ge N_e / k$ (and similarly $\max_r |m_r| \ge N_e / k$ inside $X$).
- If $u, v$ lie in different sectors among $X, Y, M$, they have opposite eigenvalues of $T_1^2$ or $T_2^2$. Since $T_1^2 \rho(q) T_1^{-2} = e^{2\pi i n / N_e} \rho(q)$ and $T_2^2 \rho(q) T_2^{-2} = e^{-2\pi i m / N_e} \rho(q)$, $\langle u, P v \rangle = 0$ unless $\sum_r n_r \equiv N_e/2 \pmod{N_e}$ or $\sum_r m_r \equiv N_e/2 \pmod{N_e}$, which implies $\max_r \max(|m_r|, |n_r|) \ge N_e / (2k)$.

In every off-diagonal entry, at least one $r \in \{1, \dots, k\}$ satisfies $m_r^2 + n_r^2 \ge N_e^2 / (4k^2)$, so $|q_r|^2 = \frac{2\pi}{N}(m_r^2 + n_r^2) \ge \frac{\pi N_e}{4 k^2}$ and $e^{-|q_r|^2/4} \le e^{-\pi N_e / (16 k^2)}$. On $\mathcal{H}_{N_e}$, each $\rho(q)$ is a sum of $N$ single-particle shifts of unit modulus acting on $N_e$-particle states, so $\|\rho(q)\|_{\mathrm{op}} \le N_e$ (verified via exact column/row $L^1$ norms). Also $|\hat f_r(q)| \le \|f_r\|_{L^1(\mathbb{R}^2)}$ and $N_e / L^2 = (4\pi)^{-1}$. Bounding the Gaussian lattice sum $\sum_{(m,n)\in\mathbb{Z}^2} e^{-\frac{\pi}{4N_e}(m^2+n^2)} \le C_0 N_e$ and the tail $\sum_{\max(|m|,|n|) \ge N_e/(2k)} e^{-\frac{\pi}{4N_e}(m^2+n^2)} \le C_1 N_e e^{-\pi N_e / (16 k^2)}$ (splitting $e^{-\frac{\pi}{4N_e}(m^2+n^2)} = e^{-\frac{\pi}{8N_e}(m^2+n^2)} e^{-\frac{\pi}{8N_e}(m^2+n^2)}$ gives $e^{-\pi N_e / (32 k^2)}$, or keeping the full exponent minus $\varepsilon$ gives $O(N_e^k e^{-\pi N_e / (16 k^2)})$ by integral comparison on $|m| \ge N_e/(2k)$ since $\int_{R}^\infty e^{-\alpha x^2} dx \le \frac{1}{2\alpha R} e^{-\alpha R^2}$!), we obtain
$$
|\langle u, B_X v \rangle| \le C'(f_1, \dots, f_k)\, N_e^k\, e^{-\pi N_e / (16 k^2)}.
$$
Since $D \le 6$ is fixed, $\|P_{\mathcal{G}_{N_e}} B_X P_{\mathcal{G}_{N_e}}\|_{\mathrm{op}} \le D \max_{u,v} |\langle u, B_X v\rangle| \le C(f_1,\dots,f_k)\, N_e^k\, e^{-\pi N_e / (16 k^2)} \to 0$. $\square$

*Remark (Why $\Gamma = (1,1)$ and $D = 12$ Pfaffian $\oplus$ anti-Pfaffian escape Automatic (S)).* In $\Gamma = (1,1)$, minimal multiplicity is $4$ ($\dim V_{+1} = 2$), and in Pfaffian $\oplus$ anti-Pfaffian ($D = 12$), each of $X, Y, M$ has multiplicity $4$ ($\dim V_{+i} = 2$). In both cases $\Theta$ can mix two orthogonal states within the same $T_1$- or $T_2$-eigenspace, allowing $\langle u, B_X u \rangle \neq 0$ (explicitly verified in Negative Control N9 of `verify_certificate.py`).

---

## 4. Theorem 3: Exact Torus Symplectic Fierz Identity and Even-Pseudopotential Kernel Collapse

For $(m,n) \in (\mathbb{Z}/N\mathbb{Z})^2$, define the normal-ordered two-body operator
$$
A(m, n) := \; :\rho(m,n)\rho(m,n)^\dagger: \; = \rho(m,n)\rho(m,n)^\dagger - N_e I = \sum_{j,k=0}^{N-1} e^{2\pi i m(j-k+n)/N}\, c^\dagger_{j+n} c^\dagger_{k-n} c_k c_j.
$$

**Theorem 3.** *For every $N_e \ge 1$ ($N = 2N_e$):*
1. *(Exact discrete symplectic Fierz identity).* For all $(m', n') \in (\mathbb{Z}/N\mathbb{Z})^2$,
   $$
   \widehat{A}(m', n') := \frac{1}{N} \sum_{m, n \in \mathbb{Z}/N\mathbb{Z}} e^{2\pi i (m n' - n m')/N}\, A(m, n) = -A(m', n') \qquad \text{on } \mathcal{H}_{N_e}.
   $$
2. *(Exact even-pseudopotential collapse and gauge invariance; an exact torus form of the standard fact that only odd relative angular momenta act on spin-polarized fermion pairs).* For every even Haldane pseudopotential $V(q) = 4\pi L_{2r}(|q|^2)$ ($r \in \mathbb{Z}_{\ge 0}$), $H_{N_e}(4\pi L_{2r})$ is an **exact scalar multiple of the identity** on $\mathcal{H}_{N_e}$:
   $$
   H_{N_e}(4\pi L_{2r}) = \frac{2\pi}{L^2}\Bigl(N_e \sum_{(m,n) \neq (0,0)} W_{\Phi_{2r}}(m,n) - N_e(N_e - 1)\, W_{\Phi_{2r}}(0,0)\Bigr) I_{\mathcal{H}_{N_e}},
   $$
   where $\Phi_{2r}(q) = L_{2r}(|q|^2) e^{-|q|^2/2}$ and $W_\Phi(m,n) = \sum_{(a,b)\in\mathbb{Z}^2} \Phi(\frac{2\pi}{L}(m+aN, n+bN))$. Consequently:
   - Adding any finite linear combination $\sum_{r=0}^K c_{2r} L_{2r}(|q|^2)$ to $V(q)$ leaves all eigenstates, energy differences, (G), and (S) strictly unchanged.
   - For the entire infinite-dimensional subspace of admissible interactions $V(q) = \sum_{r=0}^K c_{2r} L_{2r}(|q|^2)$ (including all constant interactions), $H_{N_e}(V)$ is completely flat ($\Delta = 0$, $D = \binom{2N_e}{N_e} \to \infty$), so **(G) fails** for every such $V$.

*Proof.*
**(1)** Substituting $A(m,n)$ into $\widehat{A}(m',n')$ gives
$$
\widehat{A}(m', n') = \frac{1}{N} \sum_{m, n, j, k} e^{2\pi i m(j - k + n + n')/N}\, e^{-2\pi i n m'/N}\, c^\dagger_{j+n} c^\dagger_{k-n} c_k c_j.
$$
Summing over $m \in \mathbb{Z}/N\mathbb{Z}$ yields $N\,\delta_{k \equiv j + n + n' \pmod N}$, so $k - n \equiv j + n'$, $j + n \equiv k - n'$, and $-n \equiv j - k + n' \pmod N$. Swapping $c^\dagger_{k-n'} c^\dagger_{j+n'} = -c^\dagger_{j+n'} c^\dagger_{k-n'}$ gives
$$
\widehat{A}(m', n') = -\sum_{j, k=0}^{N-1} e^{2\pi i m'(j - k + n')/N}\, c^\dagger_{j+n'} c^\dagger_{k-n'} c_k c_j = -A(m', n').
$$

**(2)** Since $L^2 = 2\pi N$, the lattice $\Lambda = \frac{2\pi}{L}\mathbb{Z}^2$ is self-dual under the symplectic pairing $e^{i q \times p}$ with covolume $\frac{4\pi^2}{L^2} = \frac{2\pi}{N}$. By 2D Poisson summation on Schwartz functions $\Phi$, the discrete symplectic Fourier transform of the folded weight $W_\Phi(m,n)$ is $\widehat{W}_\Phi = W_{\widetilde{\Phi}}$, where $\widetilde{\Phi}(p) = \frac{1}{2\pi}\int_{\mathbb{R}^2} \Phi(q) e^{i q \times p}\, d^2 q$. Since $\Phi_r(q) = L_r(|q|^2) e^{-|q|^2/2}$ satisfies $\widetilde{\Phi}_r = (-1)^r \Phi_r$, for every even $r = 2k$ we have $\widehat{W}_{\Phi_{2k}} = +W_{\Phi_{2k}}$. Therefore,
$$
\sum_{(m,n) \in (\mathbb{Z}/N\mathbb{Z})^2} W_{\Phi_{2k}}(m,n)\, A(m,n) = \sum_{(m',n')} \widehat{W}_{\Phi_{2k}}(m',n')\, \widehat{A}(m',n') = -\sum_{(m',n')} W_{\Phi_{2k}}(m',n')\, A(m',n'),
$$
forcing $\sum_{(m,n)} W_{\Phi_{2k}}(m,n) A(m,n) = 0$. Subtracting the $(0,0)$ term $W_{\Phi_{2k}}(0,0) A(0,0) = W_{\Phi_{2k}}(0,0) N_e(N_e - 1) I$ and restoring $\rho(m,n)\rho(m,n)^\dagger = A(m,n) + N_e I$ yields the exact scalar formula. $\square$

---

## 5. Theorem 4: Odd-Body Cancellation for Milestone 2 Operators and a Finite-$N$ Pair-Operator Identity at $p = 3$

Consider a $p$-body term in Milestone 2:
$$
H_p(w_p) = L^{-2(p-1)} \sum_{\substack{q_1, \dots, q_p \in \mathcal{Q}_N \\ q_1 + \dots + q_p = 0}} w_p(q_1, \dots, q_p)\, \rho(q_1) \cdots \rho(q_p),
$$
where $w_p$ is continuous, $SO(2)$-rotation-invariant, and Gaussian-bounded in every $q_i$.

**Theorem 4.** *For every odd integer $p = 2r + 1 \ge 3$, if $H_p(w_p)$ is Hermitian ($H_p^\dagger = H_p$) and $\Theta$-symmetric ($\Theta H_p \Theta^{-1} = H_p$), then:*
1. *(Vanishing of the normal-ordered $p$-body part).* The normal-ordered $p$-body component $H_p^{\mathrm{top}} = L^{-2(p-1)} \sum w_p(q_1,\dots,q_p) :\rho(q_1)\cdots\rho(q_p):$ vanishes **identically** on Fock space (for both mirror-even $O(2)$-invariant and chiral mirror-odd $SO(2)$-invariant kernels $w_p$). Thus $H_p(w_p)$ is identically an at-most-$(p-1)$-body operator.
2. *(Finite-$N$ pair-operator identity at $p = 3$; Revision 2).* For $p = 3$ the operator depends only on the part of the kernel that is **antisymmetric** under exchange of $q_1$ and $q_3$: with $w_3^-(q_1,q_2,q_3) := \frac12\bigl(w_3(q_1,q_2,q_3) - w_3(q_3,q_2,q_1)\bigr)$, at every finite $N$,
   $$
   H_3(w_3) = \frac{1}{2L^4} \sum_{\substack{q_1,q_2,q_3 \in \mathcal{Q}_N\\ q_1+q_2+q_3 = 0}} w_3^-(q_1,q_2,q_3)\,\bigl(\rho(q_1)\rho(q_2)\rho(q_3) - \rho(q_3)\rho(q_2)\rho(q_1)\bigr)
   = \frac{i}{L^4} \sum_{\substack{q_1,q_2,q_3 \in \mathcal{Q}_N\\ q_1+q_2+q_3 = 0}} w_3^-(q_1,q_2,q_3)\,\sin\!\Bigl(\frac{q_1 \times q_2}{2}\Bigr)\, Y(q_1,q_2,q_3),
   $$
   $$
   Y(q_1,q_2,q_3) := \rho(-q_3)\rho(q_3) - \rho(q_2)\rho(-q_2) + \rho(-q_1)\rho(q_1),
   $$
   using the exact GMP identity
   $$
   \rho(q_1)\rho(q_2)\rho(q_3) - \rho(q_3)\rho(q_2)\rho(q_1) = 2i\sin\!\Bigl(\frac{q_1 \times q_2}{2}\Bigr)\, Y(q_1,q_2,q_3) \qquad (q_1+q_2+q_3 = 0).
   $$
   The part of $w_3$ that is symmetric under $q_1 \leftrightarrow q_3$ contributes exactly zero (its commutator sum vanishes after relabelling $q_1 \leftrightarrow q_3$). Since $\rho(q)\rho(-q) = \rho(-q)\rho(q)$ for $q \in \mathcal{Q}_N$, collecting terms gives, at every finite $N$, the pair-operator form $H_3(w_3) = \frac{1}{2L^2}\sum_{q \in \mathcal{Q}_N} V_{\mathrm{eff},N}(q)\,\rho(q)\rho(-q)$ with one admissible choice of coefficients
   $$
   V_{\mathrm{eff},N}(q) = \frac{2i}{L^2}\Bigl[\sum_{q_1+q_2 = q} w_3^-(q_1,q_2,-q)\, s(q_1,q_2) - \sum_{q_1} w_3^-(q_1,q,-q_1-q)\, s(q_1,q) + \sum_{q_2} w_3^-(-q,q_2,q-q_2)\, s(-q,q_2)\Bigr],
   $$
   where $s(a,b) = \sin(a \times b/2)$ and all momenta in the sums range over $\mathcal{Q}_N$. (The representation by $\rho(q)\rho(-q)$ is not unique, by Theorem 3; one-body and constant terms are contained in $\rho(q)\rho(-q)$.)

   **Scope of (2).** $V_{\mathrm{eff},N}$ depends on $N$ (through the lattice $\mathcal{Q}_N$ and the normalization $L^{-2}\sum$), and it is in general only $C_4$-invariant on the lattice, not a function of $|q|$. Milestone 2 requires $N$-independent kernels. We do **not** prove that $V_{\mathrm{eff},N}$ converges to an $N$-independent kernel, nor that the many-body error of such a replacement is small enough to transfer (G) and (S). Hence (2) is a finite-$N$ operator identity only; it does **not** show that Milestone 2 at $k = 3$ reduces to Milestone 2 at $k = 2$, and the former claim to that effect (and the claim that $k \ge 4$ is a sharp threshold) is withdrawn. The parity argument of (1) does not apply to even $p$.

*Proof.*
**(1)** Inside normal ordering, swapping any two $(c^\dagger_a c_b)$ pairs swaps two creation operators ($-1$) and two annihilation operators ($-1$), net sign $+1$, so $:\rho(q_{\sigma(1)})\cdots\rho(q_{\sigma(p)}): \; = \; :\rho(q_1)\cdots\rho(q_p):$ for all $\sigma \in S_p$. Hence $H_p^{\mathrm{top}}$ depends only on the totally symmetrized kernel $w_p^{\mathrm{sym}} = \frac{1}{p!}\sum_{\sigma \in S_p} w_p \circ \sigma$. By $SO(2)$ rotation by $\pi$, $w_p^{\mathrm{sym}}(-q_1, \dots, -q_p) = w_p^{\mathrm{sym}}(q_1, \dots, q_p)$.

Now evaluate the top $p$-body normal-ordered parts of the four equal operators $H_p$, $H_p^\dagger$, $\Theta H_p \Theta^{-1}$, and $\Theta H_p^\dagger \Theta^{-1}$:
- $H_p^{\mathrm{top}}$ has kernel $w_p^{\mathrm{sym}}(q)$.
- $(H_p^\dagger)^{\mathrm{top}}$ has kernel $\overline{w_p^{\mathrm{sym}}(-q)} = \overline{w_p^{\mathrm{sym}}(q)}$ (since $(:\rho(q_1)\cdots\rho(q_p):)^\dagger = \; :\rho(-q_p)\cdots\rho(-q_1): \; = \; :\rho(-q_1)\cdots\rho(-q_p):$).
- Under $\Theta$, moving $p$ creation operators left past $p$ annihilation operators in $\Theta(c^\dagger_{a_1}\cdots c^\dagger_{a_p} c_{b_p}\cdots c_{b_1})\Theta^{-1} = c_{a_1}\cdots c_{a_p} c^\dagger_{b_p}\cdots c^\dagger_{b_1}$ costs $p^2$ transpositions, giving $(-1)^{p^2} = (-1)^p = -1$ for odd $p$, plus lower-body contractions of degree $\le p - 1$. Using $\overline{\alpha_q(j)} c^\dagger_j c_{j+n} = \alpha_{-q}(j+n) c^\dagger_{j+n-n} c_{j+n}$, we get
  $$
  \Theta\bigl(:\rho(q_1)\cdots\rho(q_p):\bigr)\Theta^{-1} = -:\rho(-q_1)\cdots\rho(-q_p): + \text{(degree } \le p - 1\text{)}.
  $$
  Thus $(\Theta H_p \Theta^{-1})^{\mathrm{top}}$ has kernel $-\overline{w_p^{\mathrm{sym}}(-q)} = -\overline{w_p^{\mathrm{sym}}(q)}$, and $(\Theta H_p^\dagger \Theta^{-1})^{\mathrm{top}}$ has kernel $-w_p^{\mathrm{sym}}(q)$.

Averaging $H_p = \frac{1}{4}(H_p + H_p^\dagger + \Theta H_p \Theta^{-1} + \Theta H_p^\dagger \Theta^{-1})$ gives a top $p$-body kernel
$$
\frac{1}{4}\bigl(w_p^{\mathrm{sym}} + \overline{w_p^{\mathrm{sym}}} - \overline{w_p^{\mathrm{sym}}} - w_p^{\mathrm{sym}}\bigr) \equiv 0.
$$

**(2)** Let $H_3 = H_3(w_3) = L^{-4}\sum w_3(q_1,q_2,q_3)\,\rho(q_1)\rho(q_2)\rho(q_3)$ be Hermitian and $\Theta$-symmetric. Then $H_3 = \Theta H_3^\dagger \Theta^{-1}$. Since $\rho(q)^\dagger = \rho(-q)$ and $\Theta\rho(q)\Theta^{-1} = -\rho(-q)$ for $q \in \mathcal{Q}_N$, with $\Theta$ antiunitary,
$$
\Theta H_3^\dagger \Theta^{-1} = L^{-4}\sum w_3(q_1,q_2,q_3)\,(-1)^3\rho(q_3)\rho(q_2)\rho(q_1),
$$
so $H_3 = \frac12(H_3 + \Theta H_3^\dagger\Theta^{-1}) = \frac{1}{2L^4}\sum w_3(q)\,(\rho_1\rho_2\rho_3 - \rho_3\rho_2\rho_1)$. Relabelling $q_1 \leftrightarrow q_3$ in the second term shows that only $w_3^-$ survives; in particular a kernel symmetric under $q_1 \leftrightarrow q_3$ gives exactly zero. With $q_1 + q_2 + q_3 = 0$ we have $q_1 \times q_2 = q_2 \times q_3 = q_3 \times q_1 =: A$, and $[\rho(q_a), \rho(q_b)] = 2i\sin(\frac{q_a \times q_b}{2})\rho(q_a + q_b)$. Expanding $\rho_1\rho_2\rho_3 - \rho_3\rho_2\rho_1 = [\rho_1,\rho_2]\rho_3 + \rho_2[\rho_1,\rho_3] + [\rho_2,\rho_3]\rho_1 = 2i\sin(A/2)\,\bigl(\rho(-q_3)\rho(q_3) - \rho(q_2)\rho(-q_2) + \rho(-q_1)\rho(q_1)\bigr)$ gives the displayed identity, and assigning the three terms of $Y$ to $q = -q_3$, $q = q_2$ and $q = -q_1$ respectively gives the formula for $V_{\mathrm{eff},N}$. Each step is an exact identity at fixed $N$; no limit is taken. (Consistency with #7210: the Milestone 1 paragraph of #7210, citing Peterson-Park-Das Sarma 2008 and Hutzel et al. 2019, states that $V_1 = 1$, $V_3 = 1/3$ is, up to a positive factor and one-body terms, the PH-symmetrized Moore-Read three-body interaction. That statement is theirs; our identity is consistent with the two-body character of such a symmetrized operator, but we do not re-derive the coefficients $V_1 = 1$, $V_3 = 1/3$.)

*Exact checks.* P10 checks the GMP identity at $q_1 \times q_2$ index $1$ ($\sin(\pi/8) \in \mathbb{Q}(\zeta_{16})$) and the pair-operator span on $N_e = 4$. P15 checks $\Theta H^\dagger\Theta^{-1} = -\sum w\,\rho_3\rho_2\rho_1$ for a generic complex kernel and that a $q_1 \leftrightarrow q_3$-symmetric kernel gives a vanishing commutator sum while its forward sum is non-zero ($N_e = 4$). P16 checks the finite-$N$ identity above, term by term, for an antisymmetric $C_4$-invariant kernel on three $C_4$-orbits of triples ($N_e = 4$). N13 rejects the former condition: for a $q_1 \leftrightarrow q_3$-symmetric kernel, $(H + \Theta H^\dagger\Theta^{-1})/2 = 0$ exactly, so that part carries no Hermitian $\Theta$-symmetric content. (At $N_e = 2$ every translation-invariant $\Theta$-odd operator vanishes, since each of $X, Y, M$ is a single 2-dimensional irrep of $\langle T_1, T_2\rangle$, so $N_e = 2$ is not informative here.) $\square$

---

## 6. Theorem 5: Exact Closed-Form Spectrum at $N_e = 2$

At $N_e = 2$ ($N = 4$, $\dim \mathcal{H}_2 = 6$), Theorem 1 gives $\dim \Gamma = 0$ and $\dim X = \dim Y = \dim M = 2$, so $\mathcal{H}_2 = \mathcal{H}_2(M) \oplus \mathcal{H}_2(X \oplus Y)$. The $15$ nonzero modes in $(\mathbb{Z}/4\mathbb{Z})^2 \setminus \{(0,0)\}$ partition into $5$ $D_4$-orbits with representatives $(0,1), (0,2), (1,1), (1,2), (2,2)$ and folded weights $W_{4,V}(m,n)$.

**Theorem 5.** *For every admissible interaction $V$, $H_2(V)$ has at most two distinct eigenvalues: $E_M(V)$ (multiplicity $2$, on $M$) and $E_{XY}(V)$ (multiplicity $4$, on $X \oplus Y$), given by the exact rational linear forms*
$$
E_M(V) = \frac{1}{2L^2}\Bigl(8 W_{4,V}(0,1) + 8 W_{4,V}(1,2) + 4 W_{4,V}(2,2)\Bigr),
$$
$$
E_{XY}(V) = \frac{1}{2L^2}\Bigl(4 W_{4,V}(0,1) + 4 W_{4,V}(0,2) + 8 W_{4,V}(1,1) + 4 W_{4,V}(1,2)\Bigr),
$$
*with exact spectral gap*
$$
E_{XY}(V) - E_M(V) = \frac{2}{L^2}\Bigl(W_{4,V}(0,2) + 2 W_{4,V}(1,1) - W_{4,V}(0,1) - W_{4,V}(1,2) - W_{4,V}(2,2)\Bigr).
$$

*Proof.* By Theorem 1, $H_2(V)$ acts as a scalar on the $2$-dimensional $M$ sector and as a scalar on the $4$-dimensional $X \oplus Y$ sector (paired by $R$). Evaluating each of the five $D_4$-orbit operators $O_{\mathrm{orb}} = \sum_{(m,n) \in \mathrm{orb}} \rho(m,n)\rho(m,n)^\dagger$ on $P_M$ and $P_{XY}$ over $\mathbb{Q}(\zeta_8)$ yields exact eigenvalues $(8, 0, 0, 8, 4)$ on $M$ and $(4, 4, 8, 4, 0)$ on $X \oplus Y$ (certified in Check P12 of `verify_certificate.py`). $\square$

---

## 7. Corollary 6: Conditional Reduction for PC-90865

Combining Theorems 1--4 gives the following conditional reduction of PC-90865:

**Corollary 6 (Conditional Reduction).**
1. *(Sufficiency for disproof).* To disprove PC-90865, it is **sufficient** to construct an admissible pair interaction $V$ (or, for Milestone 2, a Milestone 2 Hamiltonian with any $k$) satisfying **(G)** whose ground-state subspace $\mathcal{G}_{N_e}$ lies in $X \oplus Y \oplus M$ with multiplicity $\le 2$ in each sector ($D \in \{2, 4, 6}$, in particular $D = 6$ with $2_X \oplus 2_Y \oplus 2_M$) for all sufficiently large even $N_e$. Condition **(S)** then follows from Theorem 2(2), without further verification.
2. *(Necessity for proof and remaining open gap).* Conversely, any proof of PC-90865 must rule out a uniform spectral gap $\Delta > 0$ above a minimal non-$\Gamma$ TRIM multiplet ($D \in \{2, 4, 6}$) for every admissible pair interaction $V(q) = 2\pi\lambda/|q| + g(|q|)$ (modulo the even-pseudopotential kernel of Theorem 3), as well as any $D \ge 4$ multiplet in $\Gamma$ or higher-multiplicity $X, Y, M$ where $\|P_{\mathcal{G}_{N_e}} B_X P_{\mathcal{G}_{N_e}}\|_{\mathrm{op}} \to 0$ dynamically. For Milestone 2 at $k = 3$, Theorem 4(2) shows only that, at each finite $N$, a Hermitian $\Theta$-symmetric Hamiltonian equals a pair operator with an $N$-dependent kernel $V_{\mathrm{eff},N}$; since no convergence to an $N$-independent kernel with control of the many-body error is proved, $k = 3$ is **not** reduced to the $k = 2$ case of Milestone 2 here, and remains open as a separate question.

---

## 8. Computational Certification Summary

The self-contained exact-arithmetic script `verify_certificate.py` (standard library only, no floats, no `math`/`time`/`random` imports, `if not __debug__: sys.exit(2)` guard, no timing output) runs **16 positive checks** (P1--P16) and **13 negative controls** (N1--N13) over exact $\mathbb{Q}$ and $\mathbb{Q}(\zeta_{16})$; the output is in `check_output.txt`. It checks the symmetry algebra on $N_e = 2$ ($\dim 6$) and $N_e = 4$ ($\dim 70$), the character and sector-dimension formulas for $N_e = 2, 4, 6, 8, 10, 12$, quaternionic Kramers doubling in $\Gamma = (1,1)$, diagonal vanishing of $B_X$ on minimal non-$\Gamma$ TRIM irreps (and non-vanishing in $\Gamma$), the discrete symplectic Fierz identity $\widehat{A} = -A$, even-pseudopotential collapse versus odd-pseudopotential non-collapse, the $p = 3$ GMP identity and pair-operator span, the $\Theta$/Hermitian projection and the vanishing of the $q_1 \leftrightarrow q_3$-symmetric part (P15, N13), the finite-$N$ pair-operator identity (P16), the $N_e = 2$ closed-form spectrum, and the Milestone 1 Laguerre expansion. These finite checks support the general proofs; they are not a substitute for them.
