# Results Summary - PC-90865 (Particle-Hole-Symmetric Half-Filled Landau Level)

## Verdict
**Partial progress (five theorems and a conditional reduction corollary; the full problem remains open).** Revised 2026-12-28 (Revision 2, see `REVISIONS.md`).

We do **not** claim to prove or disprove the full PC-90865 problem (whether (G) and (S) are mutually incompatible for every admissible pair interaction $V(q) = 2\pi\lambda/|q| + g(|q|)$ as $N_e \to \infty$). We prove finite-torus structural, symmetry, spectral and odd-body identities for $H_{N_e}(V)$ and for finite-$N$ Milestone 2 operators, together with a conditional reduction corollary.

## Credit to the problem statement (#7210)
- **Remark 3 of #7210** already gives $T_1T_2 = -T_2T_1$, $\Theta^2 = (-1)^{N_e}$, $\Theta T_a\Theta^{-1} = -T_a$, the fourfold degeneracy in the $(1,1)$ sector, the allowed twofold levels in the other three sectors, and the room for $D = 6$ (used in Theorem 1). Evenness of every multiplicity (so $D$ odd, including $D = 1$, is excluded) follows immediately from it.
- **Remark 1 of #7210** already gives the exact identity $\langle X\rangle = (-1)^k\langle X^\dagger\rangle$ for $\Theta\psi \propto \psi$, which is the diagonal step of Theorem 2(2).
- **Milestone 1 paragraph of #7210** (citing Peterson-Park-Das Sarma 2008 and Hutzel et al. 2019) states that $V_1 = 1$, $V_3 = 1/3$ is, up to a positive factor and one-body terms, the PH-symmetrized Moore-Read three-body interaction.

**New here:** the relations with $R$ and $\mathcal{I}$, the character and sector-dimension formulas, the divisibility by $4$ in $X \oplus Y$ and $8$ on non-TRIM orbits with the consequences for $D \equiv 2 \pmod 4$ and $D = 2$ (Theorem 1); the off-diagonal decay bound in Theorem 2(2); Theorems 3, 4 and 5; and Corollary 6.

## Summary of Results

| Result | Statement (exact torus LLL model $H_{N_e}(V)$, $N = 2N_e$, $N_e$ even) | Certificate Checks |
| :--- | :--- | :--- |
| **Theorem 1** | Symmetry algebra $\langle T_1, T_2, \mathcal{I}, R, \Theta \rangle$. From Remark 3 of #7210: $T_1T_2 = -T_2T_1$, $\Theta^2 = +I$, $\Theta T_a\Theta^{-1} = -T_a$, multiplicity $4\mathbb{Z}$ in $\Gamma$, even multiplicities (no odd $D$). New: $R\Theta = (-1)^{N_e/2} i\,\Theta R$, $\mathcal{I}\Theta = -\Theta\mathcal{I}$; character $\mathrm{Tr}(T_1^{2r}T_2^{2s}) = (-1)^d \binom{2d}{d}$ ($d=\gcd(r,s,N_e)$) and Möbius/Jordan-totient sector dimensions; multiplicity $4\mathbb{Z}$ in $X \oplus Y$, $8\mathbb{Z}$ on non-TRIM orbits; $D \equiv 2 \pmod 4$ needs an odd number of 2-dimensional irreps in $M$; $D = 2$ forces $\mathcal{G}_{N_e} \subset M$. | P1, P2, P3, P4, P5; N1, N2, N3, N4, N10, N12 |
| **Theorem 2** | (S) is equivalent to $\|P_{\mathcal{G}_{N_e}} B_X P_{\mathcal{G}_{N_e}}\|_{\mathrm{op}} \to 0$ for the Hermitian $\Theta$-odd $B_X = \frac{i^{k-1}}{2}(X - (-1)^k X^\dagger)$; spectral reflection and trace vanishing on $\Theta$-invariant subspaces. If (G) holds with $\mathcal{G}_{N_e}$ in $X, Y, M$ with multiplicity $\le 2$ per sector ($D \in \{2, 4, 6\}$), then (S) holds, with $\|P B_X P\| = O(N_e^k e^{-\pi N_e / (16 k^2)})$. The diagonal step is Remark 1 of #7210; the off-diagonal decay bound is new. | P6, P7, P14; N9, N11 |
| **Theorem 3** | Exact discrete symplectic Fierz identity $\widehat{A}(m',n') = -A(m',n')$ for $A(m,n) = \; :\rho(m,n)\rho(m,n)^\dagger:$. Every even Haldane pseudopotential $V(q) = 4\pi L_{2r}(|q|^2)$ gives an exact scalar multiple of $I$ on $\mathcal{H}_{N_e}$ (an exact torus form of the standard fact that only odd relative angular momenta act on spin-polarized fermion pairs), so (G) fails on their span. | P8, P9, P13; N5, N6 |
| **Theorem 4** | (1) For every odd $p \ge 3$, a Hermitian, $\Theta$-symmetric, rotation-invariant $p$-body Milestone 2 operator has zero normal-ordered $p$-body part. (2) **Revised:** at $p = 3$ only the part of $w_3$ antisymmetric under $q_1 \leftrightarrow q_3$ contributes (the symmetric part cancels exactly), and at every finite $N$, $H_3(w_3) = \frac{1}{2L^2}\sum_q V_{\mathrm{eff},N}(q)\rho(q)\rho(-q)$ with an explicit **$N$-dependent** kernel $V_{\mathrm{eff},N}$. This is a finite-$N$ operator identity; convergence to an $N$-independent kernel and transfer of (G)/(S) are **not** proved, so no reduction of Milestone 2 at $k = 3$ to $k = 2$ is claimed. | P10, P11, P15, P16; N7, N8, N13 |
| **Theorem 5** | Exact closed-form spectrum of $H_2(V)$ ($N_e = 2$, $\dim 6$) for every admissible $V$: two eigenvalues $E_M(V)$ (mult $2$) and $E_{XY}(V)$ (mult $4$) as exact rational linear forms in the five folded $D_4$-orbit weights $W_{4,V}(m,n)$. | P12 |
| **Corollary 6** | **Conditional reduction**: a uniform gap (G) above a minimal $X, Y, M$ multiplet ($D \in \{2, 4, 6\}$) would suffice to disprove PC-90865 (with (S) from Theorem 2(2)); proving PC-90865 requires ruling out such a gap for all admissible $V$ (modulo even pseudopotentials), plus dynamically symmetric $D \ge 4$ multiplets. Milestone 2 at $k = 3$ is not reduced to $k = 2$. | P1--P16; N1--N13 |

## Verification Record
- **Script:** `verify_certificate.py` (Python standard library only, `fractions.Fraction` and exact cyclotomic field $\mathbb{Q}(\zeta_{16})$, no floats, no `math`/`time`/`random` imports, `if not __debug__: sys.exit(2)` guard, no timing output).
- **Normal run:** `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt` - exit code `0`, **16/16 positive checks PASSED**, **13/13 negative controls PASSED**, ends with `ALL_CHECKS_PASSED`; a rerun is byte-identical.
- **Assertion-stripped run:** `python3 -O verify_certificate.py` - exit code `2`.

## Open
- Whether $V_{\mathrm{eff},N}$ of Theorem 4(2) converges to an $N$-independent kernel, with many-body error control strong enough to transfer (G) and (S).
- The full PC-90865 problem and Milestone 1.
