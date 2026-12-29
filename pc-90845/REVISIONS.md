# PC-90845: Revision 2 (2026-12-28)

This file answers the needs-changes review on issue #8405 (maintainer comment of 2026-12-26) point by point.

## Point 1: Theorem 4(3), third-moment remainders. Verdict: fixed

- **Single layer.** We re-derived the potential part from the operator identity
  $[A_q^\dagger,[V,A_q]] = -\ell^{-2}\sum_{k\neq 0}(q\cdot k)^2\hat v(k)\,[(|\rho_k|^2 - N) - (|\rho_{k-q}|^2 - N)]$.
  The only term with $k - q = 0$ contributes $N(N-1)|q|^4\hat v(q)/\ell^2$, and this term is the source of the diagonal correction. The maintainer is right: the diagonal term is $-|q|^4\hat v(q)/(2\ell^2)$, without the factor $S_N(q)$. Rechecking also showed that Revision 1 dropped the $k = \pm q$ terms of the correlation sum. With the convention $\hat v(0) := 0$ these terms must stay; together they equal $\ell^{-2}|q|^4(2\hat v(2q) - \hat v(q))(S_N(q) - 1)$. The corrected statement is
  $R_N^{\mathrm{int}}(q) = -\frac{|q|^4\hat v(q)}{2\ell^2} + \frac{1}{4\ell^2}\sum_{k\neq 0}B_v(q,k)(S_N(k)-1)$.
- **Bilayer.** The remainder $R_{N,d}^{\mathrm{int},\pm}(q)$ is now written out in full in Theorem 4(3), with a complete derivation in the proof. It consists of the intralayer part with $(S_d^{(x)} + S_d^{(y)})/2$ and the same diagonal term, plus the interlayer part $\frac{1}{4\ell^2}\sum_{k\neq 0}B_w^\pm(q,k)C_d(k)$ with $C_d(k) = N^{-1}\langle\rho^{(x)}_{-k}\rho^{(y)}_k\rangle_d$. The interlayer part has no diagonal correction.
- **Checks.** The double commutators are multiplication operators, so the identities must hold at every particle configuration and for every even potential. The verifier evaluates the left side directly in position space on configurations of the grid $(\ell/4)\mathbb Z^2$, where all phases are powers of $i$. It uses two cut-off potentials with rational Fourier coefficients. P12 covers $N = 2$ and $N = 5$ (12 cases, including the explicit $k = \pm q$ contribution). P17 covers the bilayer with $N = 2$ and $N = 3$ per layer (12 cases, both signs). Negative controls: N13 rejects the Revision 1 single-layer formula, N14 rejects the variant with the corrected diagonal term but without the $k = \pm q$ terms, and N15 rejects the Revision 1 verbal bilayer description.
- **Not re-examined.** For Coulomb potentials the $k$-sums are understood as limits of partial sums, as in Revision 1; this revision does not re-examine their convergence.

## Point 2: Theorem 6. Verdict: weakened (withdrawn)

We agree with the maintainer. The unitary was arbitrary and the remainders were defined by subtraction. Choosing $U\Psi_0 = \Psi_d$ in (U) gives $R_N^{\mathrm{fwd}}/\ell^2 = (E_N(d) - 2E_N)/\ell^2 - \sum_q\mathcal Q_q^{\mathrm{sq}}$. The hypothesis then becomes a statement about ground-state energies that is essentially the Milestone 1 inequality; the same holds for (L1) with $U^\dagger\Psi_d = \Psi_0$. Theorem 6 is withdrawn in full, and a short note explaining why now stands in its place. We have not constructed an explicit unitary with controlled remainders, so we offer no replacement statement. Milestones 1 and 2 are listed as open. P18 and N16 record the collapse algebra, and P15 is relabelled as an algebraic identity only.

## Point 3: Theorem 3(3), perturbation-theory comparison. Verdict: fixed (removed)

The comparison is removed. The maintainer's scaling is consistent with simple bookkeeping in rescaled units. The energy per area is $n^2 g^2 e_2(\tilde d)$ with $g^2 = 1/n$ and, heuristically, $e_2 \sim 1/\tilde d$, which gives $\sqrt n/d$ in Hartree units, not $r_s^2\sqrt n/d$. We do not derive the free-fermion coefficient and make no claim about it. N11 now rejects the superseded scaling. While checking this item we also found that the dilatation $U_n$ had been written in the inverse direction. It is corrected to $(U_n\Psi)(\tilde x,\tilde y) = n^{-N}\Psi(n^{-1/2}\tilde x, n^{-1/2}\tilde y)$, mapping the torus of side $\ell$ onto the torus of side $\sqrt N$, and P09 checks the normalisation.

## Other changes

- Overclaims are softened in [proof.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/{{SHA}}/pc-90845/proof.md), [RESULTS.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/{{SHA}}/pc-90845/RESULTS.md) and the issue body: "unconditional", "proved from first principles" and "rigorous" no longer appear in the summary statements. The theorems are described as holding under their stated hypotheses, and Theorem 5 is described as a statement about quadratic functionals, not about energies.
- [verify_certificate.py](https://github.com/DavetheSlayer/physics-commons-solutions/blob/{{SHA}}/pc-90845/verify_certificate.py) now imports only `sys` and `fractions.Fraction`. Integer `isqrt` and `factorial` are implemented locally, the timing output is gone, and a `float()` in an error message was removed. Results: 18/18 positive checks, 16/16 negative controls rejected, exit code 0; a rerun is byte-identical to [check_output.txt](https://github.com/DavetheSlayer/physics-commons-solutions/blob/{{SHA}}/pc-90845/check_output.txt); `python3 -O` exits with code 2.
- [log.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/{{SHA}}/pc-90845/log.md) has a dated Revision 2 entry. Earlier entries are kept as history.
