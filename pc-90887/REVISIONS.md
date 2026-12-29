# PC-90887: Revision record

## Revision 2 (2026-12-28): response to the maintainer review on Issue #8582

Reviewer: @Schuture (needs-changes review of 2026-12-26 UTC). Both points were re-derived independently before editing.

### Point 1: sharpness claim of Theorem 6. Verdict: weakened (sharpness restricted; bound unchanged)

- **Check.** The ratio is $\rho_{2,\Psi}/(\rho_\Psi\otimes\rho_\Psi) = (1+s^2) f(u,v)$ with $f(u,v) = (u+v)^2/((1+2su+u^2)(1+2sv+v^2))$ and $u = \phi_2/\phi_1$ at $\mathbf{r}_1$, $v$ at $\mathbf{r}_2$. For identical orbitals ($s = 1$) $u \equiv v \equiv 1$ and the ratio is identically $1/2$, not $2$. For the $1s$ pair $u = (\beta/\alpha)^{3/2}e^{(\alpha-\beta)|\mathbf{r}|} \ge (\beta/\alpha)^{3/2}$, so the limit $u \to 0$ used in the Revision 1 proof cannot be taken. The maintainer is right.
- **Change.** Theorem 6(a), the pointwise bound $\rho_{2,\Psi} \le (1+s^2)\rho_\Psi\otimes\rho_\Psi$ and $\|T_\Psi\|_{\mathrm{HS}}^2 \le 4(1+s^2)^2$, is unchanged. The claim that the bound is sharp for every such singlet is withdrawn and replaced by:
  - (b) $1+s^2$ is the essential supremum of the ratio if and only if $\phi_2/\phi_1$ has essential infimum $0$ and essential supremum $\infty$. If the infimum is $m > 0$ the ratio is at most $(1+s^2)/(1+sm)$; if the supremum is $M < \infty$ it is at most $(1+s^2)/(1+s/M)$. Equal-width Gaussians with different centres (overlap $e^{-|\mathbf{d}|^2/4}$) realize every $s \in (0,1)$ with supremum $1+s^2$, as the maintainer noted.
  - (c) For the $1s$ pair the exact supremum is $(1+s^2)/(1+2sm+m^2)$, $m = (\beta/\alpha)^{3/2}$, proved by an explicit polynomial decomposition; e.g. $(\alpha,\beta) = (4,1)$: $1262144/1143625$ versus $1+s^2 = 19721/15625$.
  - The overlap range is corrected to $s \in (0,1]$ (strictly positive orbitals have positive overlap).
- **Files.** [proof.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/{{SHA}}/pc-90887/proof.md) Section 7 and the Theorem 6 summary; [RESULTS.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/{{SHA}}/pc-90887/RESULTS.md).
- **Verifier.** P21 (non-sharpness bounds on 768 exact grid points; identical orbitals give $1/2$), P22 (exact $1s$ supremum for four $(\alpha,\beta)$ pairs), P23 (Gaussian-type ratio range gives $1+s^2$ in the limit); negative controls N15 (rejects sup $= 2$ at $s = 1$) and N16 (rejects sup $= 1+s^2$ for the $1s$ pair).

### Point 2: Theorem 5 and the comparison with Appendix D of arXiv:2611.21431. Verdict: fixed (repaired as suggested; "strengthens" withdrawn)

- **Check.** In Revision 1 the bumps $\chi_1, \chi_2$ had compact support inside $(0,2)^3$ and the cubes $C_n$ did not tile $\mathbb{R}^3$, so $\rho_\Psi = 0$ on open sets. $T_\Psi$ is defined here (Section 1) and in arXiv:2611.21431 (eq. (162): $\rho_\Psi > 0$ almost everywhere, standing assumption of their Section IV) only under $\rho_\Psi > 0$ a.e. The Appendix D example of arXiv:2611.21431 has density $\sum_n p_n \mathbb{1}_{C_n}$ on a tiling of $\mathbb{R}^3$ and the paper notes it is strictly positive almost everywhere. The maintainer is right: the Revision 1 Theorem 5 was not an admissible example.
- **Change.** Theorem 5 now uses the maintainer's repair: unit cubes $\mathbf{z} + (0,1)^3$ tiling $\mathbb{R}^3$, and $C^\infty$ orbitals $\chi_1, \chi_2$ that are strictly positive on the two open halves of each cube and vanish to all orders on their boundaries (products of $e^{-1/(x(1/2-x))}$-type factors). Then $\Psi \in \bigcap_k \mathcal{H}^k$, $\rho_\Psi \in C^\infty$, $\rho_\Psi > 0$ off the null set of half-cube faces, $\rho_\Psi \le C w(|\mathbf{r}|)$ for any positive nonincreasing $w$, and $T_\Psi = \bigoplus_n T_n$ with the $2\times 2$ block of arXiv:2611.21431 eq. (313), so $1$ is an eigenvalue of infinite multiplicity and $T_\Psi$ is not compact. For $N \ge 3$ each cube is split into $N$ slabs carrying a Slater determinant, and $N - 1$ is an eigenvalue of infinite multiplicity.
- **Attribution.** "Strengthens Appendix D" is withdrawn. The tiling, the $p_n$-independence, the $2\times 2$ block and the extension to general $N$ are credited to arXiv:2611.21431, Appendix D (eqs. (310)-(319)). What is added is only that the same mechanism works with $\Psi \in \bigcap_k \mathcal{H}^k$ and $\rho_\Psi \in C^\infty$ (their orbitals are indicator functions, so $\Psi \notin \mathcal{H}^1$).
- **Files.** [proof.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/{{SHA}}/pc-90887/proof.md) Section 6 and the Theorem 5 summary; [RESULTS.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/{{SHA}}/pc-90887/RESULTS.md).
- **Verifier.** P24 (tiled discretized model, $N = 2$: $\rho > 0$ on every cell, eigenpairs $1$ and $-(1-2t)^2$ per cube, no cross-cube coupling, independent of $p_n$), P25 ($N = 3$ slab model: $T\sqrt{\rho_n} = 2\sqrt{\rho_n}$ in each cube); negative control N17 (rejects the Revision 1 density, which vanishes on cells of positive volume).

### Verifier

`verify_certificate.py`: 25/25 positive certificates and 17/17 negative controls (was 20/20 and 14/14). Normal run exits 0, `check_output.txt` is regenerated with `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt` and a rerun is byte-identical, and `python3 -O verify_certificate.py` exits 2.

### Not changed / not re-audited

Theorems 1-4 were not raised and were not re-audited in this revision.
