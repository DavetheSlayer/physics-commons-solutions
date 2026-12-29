# Research Log — PC-90869 (Half-Filled Lowest Landau Level in a Weak Periodic Potential)

## 2026-12-25 — Session 1 (RMPR 4.0.0-alpha.5)

1. **Startup and Initialization**:
   - Loaded `rmpr4-alpha` (runtime `4.0.0-alpha.5`, manifest `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`) and initialized project at `/workspace/yang-mills/rmpr4/pc90869/` with `source_policy = literature_enabled`.
   - Read full problem statement `/workspace/yang-mills/rmpr4/pc-90869_problem.md` (Physics Commons issue `#7224`).
   - Opened and verified primary arXiv abstracts: `arXiv:2403.14747` (Abouelkomsan–Paul–Stern–Fu 2025), `arXiv:2311.16761` (Stern–Fu 2024), `arXiv:2602.02428` (Yue–Pichler–Knap–Stern 2026), and `arXiv:2106.15623` (Else–Senthil 2021).

2. **Exact Algebraic & Spectral Exploration**:
   - Derived the exact Weyl–Heisenberg / Girvin–MacDonald–Platzman (GMP) algebra for $\rho(q) = d\Gamma(W(m,n))$, lattice periodicity $\rho(m+kN, n+\ell N) = (-1)^{kn+\ell m}\rho(m,n)$, and exact folded Coulomb representation with super-exponentially small zero-mode term $c_M \hat{N}_e^2$.
   - **Critical bug caught during numerical cross-check**: In an initial scratch probe on $M=2$, writing $\rho(m,n)\rho(-m\bmod N, -n\bmod N)$ instead of $\rho(m,n)\rho(m,n)^\dagger$ missed the folding sign $(-1)^{m+n}$ at $(m,n)=(2,1)$ and flipped the sign of the $v_{21}$ orbit; corrected to $\rho(m,n)\rho(m,n)^\dagger$ and turned this exact catch into Negative Control `N2`.
   - Discovered and proved the exact LLL torus static structure factor sum rule $\sum_{(m,n)\ne (0,0)}\rho(m,n)\rho(m,n)^\dagger = (N+1)\hat{N}_e(N-\hat{N}_e)$ on all of Fock space.
   - Discovered and proved the exact Fock-space double-commutator identity $\sum_k(c_k[\rho(q)\rho(q)^\dagger, c_k^\dagger] + c_k^\dagger[\rho(q)\rho(q)^\dagger, c_k]) = N I - 4\rho(q)\rho(q)^\dagger$ for all $q \notin (N\mathbb{Z})^2$, yielding the universal charge-gap upper bound of Theorem 2.
   - Rejected a naive global complex-strip analyticity argument for gapped flux decay because $\|V(\theta)\| = O(N)$ shrinks the strip width as $1/N$; retained only the fixed-$M$ Kato contour-integral periodicity theorem (Theorem 3(3); its single-level doublet part was completed in Revision 3).
   - Proved the exact closed-form finite-$M$ free-fermion Drude weight $A_M^{\mathrm{free}, C_4}(v) = \frac{2v}{M^2}(\frac{2}{\sin^2(\pi/M)} - 1)$ for all even $M \ge 2$ via the $2$-to-$1$ $(u, w) = (r+t, r-t)$ factorization (Theorem 4).
   - Solved the interacting $M = 2$ ($N = 4$) torus model in exact closed form in the Bloch basis over $\mathbb{Q}(\zeta_8)$ (Theorem 5), showing simultaneous diagonalizability, $F \equiv 0$, $A_2(\varepsilon, \psi_6) = v$, and $v$-independent $\Delta_2(v) = 2(c_0 + v_{22} - 2v_{20} - 4v_{11}) < 0$ attaining exact equality in Theorem 2 at $v = 0$.

3. **Pure-Rational Verification & Packaging**:
   - Built `verify_certificate.py` using only `fractions.Fraction` (exact $\mathbb{Q}(\zeta_8)$ and $\mathbb{Q}[\sqrt{3}]$ arithmetic, zero floats, zero `math` imports).
   - Caught and fixed the $C_4$ Fourier rotation direction $F_1 W(m,n) F_1^\dagger = W(n, -m)$ (rotation by $-90^\circ$) on the first run.
   - Verified `python3 -I -B verify_certificate.py > check_output.txt` passes with exit code `0`, `14/14` positive checks, `12/12` negative controls, `0.6805s`, `ALL_CHECKS_PASSED`, and `python3 -O -I -B verify_certificate.py` exits with code `2`.
   - Authored `proof.md`, `RESULTS.md`, `log.md`, and `issue_draft.md`, and cleaned all temporary `_scratch/` files.

## 2026-12-28 Revision 2 (maintainer review on issue #8012)
- Point 1: confirmed by re-deriving the zero mode: with $H_{\mathrm{int}} = \frac{1}{2L^2}\sum\cdots$ and $L^2 = 2\pi M^2$, the prefactor of $c_M$ is $\frac{1}{2\sqrt{2\pi}M^3}$, not $\frac{1}{\sqrt{2\pi}M^3}$. Corrected Theorem 1(2),(4) and the bound ($\frac{9}{\sqrt{2\pi}M}e^{-\pi M^2} < \frac{4}{M}e^{-\pi M^2}$). Theorem 5 already used the correct $c_0 = \widetilde V_2(0,0) \approx 3.48\times10^{-7}$. New checks P15 (prefactor bookkeeping), P16 (rational interval certificate $2Nc_2 \in (2.78, 2.79)\times10^{-6}$), N13 (old prefactor rejected).
- Point 2: added `proof.md` Section 1.1 crediting Remarks 3, 5 and 6 of #7224 and stating what is added; softened "unconditional", "lock down" and "complete self-contained rigorous" wording.
- Verifier: removed the wall-clock timing line (and `import time`) so the output is deterministic; 16 positive checks, 13/13 negative controls. Earlier entries above are kept as history.

## 2026-12-28 Revision 3 (round-2 maintainer review on issue #8012, 2026-12-29 UTC)
- Point 1 (single levels of a centre-of-mass doublet, Theorem 3(3)): the maintainer is right that the degree bound was shown only for the multiplet trace $\Sigma_*$, and that $4\pi/M$-periodicity of a single level restricts harmonics but not the order in $v$. Followed the suggested route: the $v^k$ coefficients of $T_* = \mathrm{Tr}(P_* H^2)$ are trigonometric polynomials of degree $\le k$ and $T_*$ is $2\pi/M$-periodic, so the squared splitting $\mathcal{S}_* = 2T_* - \Sigma_*^2$ has $\theta$-independent coefficients below $v^M$. Square-root step done in two cases: leading order $j < M$ (then $j$ even, $s_j > 0$, levels split, $\theta$-dependence $O(v^{M - j/2})$ with $M - j/2 \ge M/2 + 1$) and $\mathcal{S}_* = O(v^M)$ (values $O(v^{M/2})$; curvature $O(v^{M/2})$ if $s_M(0) > 0$). The single-level curvature claim is withdrawn in the remaining degenerate case ($s_M(0) = 0$); an explicit function with all the properties used shows the argument cannot give it there.
- Verifier: P17 (identity $(E_+ - E_-)^2 = 2\,\mathrm{Tr}A^2 - (\mathrm{Tr}A)^2$, exponent bookkeeping, odd leading order excluded), P18 (exact Kato series, solved order by order from $P^2 = P$ and $[H, P] = 0$, on four $\mathbb{Z}_M$ ring models with $M = 4, 6$), N14 (periodicity alone allows $v\cos(M\theta/2)$), N15 (degenerate-case curvature $M^2|v|^{M/2-1}$). 18 positive checks, 15/15 negative controls; `python3 -O` exits 2. Earlier entries are kept as history.
