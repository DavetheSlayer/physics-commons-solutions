# Results Summary — PC-90865 (Particle-Hole-Symmetric Half-Filled Landau Level)

## Verdict
**Partial Progress (5 Unconditional Theorems + Exact Conditional Reduction Corollary; Full Conjecture Remains Open).**

We do **not** claim to prove or disprove the full PC-90865 conjecture (whether (G) and (S) are mutually incompatible for every admissible pair interaction $V(q) = 2\pi\lambda/|q| + g(|q|)$ as $N_e \to \infty$). Instead, we establish five unconditional structural, symmetry, spectral, and multi-body collapse theorems directly on the exact torus LLL model $H_{N_e}(V)$ (and Milestone 2), together with an Exact Conditional Reduction Corollary isolating the precise remaining gap.

## Summary of Proved Results

| Result | Statement (Exact Torus LLL Model $H_{N_e}(V)$, $N = 2N_e$, $N_e$ even) | Certificate Checks |
| :--- | :--- | :--- |
| **Theorem 1** | Full square-torus symmetry algebra $\langle T_1, T_2, \mathcal{I}, R, \Theta \rangle$ ($R\Theta = (-1)^{N_e/2} i\,\Theta R$, $\mathcal{I}\Theta = -\Theta\mathcal{I}$); exact character $\mathrm{Tr}(T_1^{2r}T_2^{2s}) = (-1)^d \binom{2d}{d}$ ($d=\gcd(r,s,N_e)$) and Möbius/Jordan-totient sector dimensions; exact multiplicity divisibility ($4\mathbb{Z}$ in $\Gamma$, $2\mathbb{Z}$ in $M$, $4\mathbb{Z}$ in $X \oplus Y$, $8\mathbb{Z}$ in non-TRIM); unconditional exclusion of odd $D$ (in particular $D = 1$) and $M$-sector requirement for $D \equiv 2 \pmod 4$. | P1, P2, P3, P4, P5; N1, N2, N3, N4, N10, N12 |
| **Theorem 2** | Exact operator-norm equivalence of (S) with $\|P_{\mathcal{G}_{N_e}} B_X P_{\mathcal{G}_{N_e}}\|_{\mathrm{op}} \to 0$ for Hermitian $\Theta$-odd $B_X = \frac{i^{k-1}}{2}(X - (-1)^k X^\dagger)$; exact spectral reflection & trace vanishing on $\Theta$-invariant subspaces; **Automatic (S) Theorem**: any gapped ground-state manifold supported in $X, Y, M$ with multiplicity $\le 2$ per sector ($D \in \{2, 4, 6}$, including $D = 6$ PH-Pfaffian) satisfies (S) **automatically** with exponential convergence $O(N_e^k e^{-\pi N_e / (16 k^2)})$. | P6, P7, P14; N9, N11 |
| **Theorem 3** | Exact discrete symplectic Fierz identity $\widehat{A}(m',n') = -A(m',n')$ for $A(m,n) = \; :\rho(m,n)\rho(m,n)^\dagger:$. Via 2D Poisson summation and Laguerre-Gaussian self-duality, every even Haldane pseudopotential $V(q) = 4\pi L_{2r}(|q|^2)$ collapses to an **exact scalar multiple of $I$** on $\mathcal{H}_{N_e}$, giving exact gauge invariance of $H_{N_e}(V)$ under even pseudopotentials and unconditional failure of (G) on their entire infinite-dimensional span. | P8, P9, P13; N5, N6 |
| **Theorem 4** | **Exact Odd-Body Collapse for Milestone 2**: for every odd $p = 2r + 1 \ge 3$, every Hermitian, $\Theta$-symmetric, $SO(2)$-rotation-invariant $p$-body interaction (whether mirror-even or chiral mirror-odd) has identically zero normal-ordered $p$-body part. At $p = 3$, Milestone 2 collapses **identically** to a pure two-body interaction plus constant on $\mathcal{H}_{N_e}$ (explaining Milestone 1's $V_1 = 1, V_3 = 1/3$ reduction and proving $k \ge 4$ is the sharp threshold for genuinely multi-body $\Theta$-symmetric interactions). | P10, P11; N7, N8 |
| **Theorem 5** | Exact closed-form spectrum of $H_2(V)$ ($N_e = 2$, $\dim 6$) for every admissible $V$: two eigenvalues $E_M(V)$ (mult $2$) and $E_{XY}(V)$ (mult $4$) as exact rational linear forms in the five folded $D_4$-orbit weights $W_{4,V}(m,n)$. | P12 |
| **Corollary 6** | **Exact Conditional Reduction**: exhibiting a uniform gap (G) above a minimal $X, Y, M$ multiplet ($D \in \{2, 4, 6}$) is *sufficient* to disprove PC-90865 (with (S) automatic); proving PC-90865 requires ruling out such a uniform spectral gap for all admissible $V$ (modulo even pseudopotentials), plus dynamically symmetric $D \ge 4$ multiplets. | P1--P14; N1--N12 |

## Verification Record
- **Script:** `verify_certificate.py` (pure Python standard library, `fractions.Fraction` + exact cyclotomic field $\mathbb{Q}(\zeta_{16})$, zero floats, zero `math` imports, `if not __debug__: sys.exit(2)` guard).
- **Normal run:** `python3 -I -B verify_certificate.py > check_output.txt` — exit code `0`, **14/14 positive checks PASSED**, **12/12 negative controls PASSED**, runtime `2343.03 ms`, ends with `ALL_CHECKS_PASSED`.
- **Assertion-stripped run:** `python3 -O -I -B verify_certificate.py` — exit code `2`.
