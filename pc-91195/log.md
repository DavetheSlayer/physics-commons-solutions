# RMPR4-Alpha Research & Verification Log — PC-91195

- **Runtime:** `rmpr4-alpha` (`4.0.0-alpha.5`), working state in `/workspace/yang-mills/rmpr4/pc91195_work/`.
- **Target:** Physics Commons PC-91195 (Issue #10319).
- **Stage 1 (Problem intake & structural decomposition):**
  - Read full specification in `/workspace/yang-mills/rmpr4/pc-91195_problem.md`.
  - Identified exact local $\mathbb{Z}_2^N$ bond-reversal gauge symmetry, unit-Jacobian $(R, b)$ metric $\|\nabla_r f\|_2^2 = \frac{1}{2}\|\nabla_R f\|_2^2 + 2\|\nabla_b f\|_2^2$, exact CG marginal $\mathrm{LSI}(2\rho_0/m^2)$ contraction, averaged $R$-independent fiber LSI splitting, and unconstrained repulsive $k$-point correlation and bond-tail domination via the exact 3D pair integral $I_v$ (Theorem 1).
- **Stage 2 (Pair-potential gadget engineering & exact rational certification):**
  - Proved the exact unconditional cage-repulsion identity $\min_c \|x - r_{j,c}\|_2^2 = \|x - R_j\|_2^2 + \frac{1}{4}\|b_j\|_2^2 - |(x - R_j)\cdot b_j|$.
  - Engineered and verified two complementary rational gadget families in $\mathcal{V}_{\mathrm{rat}}(r_c, B_2)$: (a) a zero-$U_{\mathrm{cc}}$ unified Spin-Confiner / FM / Field / Hard-Core family at $r_c = 3, \ell = 1$ with exact Pythagorean witnesses $u_\pm = (\frac{119}{169}, \pm\frac{120}{169}, 0)$, and (b) a compact shared-cage 2D slab at $r_c = 1, d = \frac{3}{2}, z_c = \frac{7}{10}$ with uniform cone-to-cone FM separation (Theorem 2).
- **Stage 3 (Adversarial audit & sharpening of Theorem 3):**
  - Caught two subtle continuous-space Peierls pitfalls during self-audit: (i) shared-cage collar energy on rim spins if bad spins' cages are replaced, and (ii) intra-block cage-cage energy $U_{\mathrm{cc}}$ competition when 4 non-shared cages sit in the same polar cap.
  - Resolved both cleanly and honestly: proved unconditional $U_{\mathrm{cc}} \equiv 0$ exponential fiber collapse in $c_4$ on a positive-measure open neighborhood of $R_{\mathrm{DW}}$ (Theorem 3a-3b) and exact $M$-scaling 2D Peierls collapse at fixed $c_4 \ge 2000$ on the fixed-cage spin fiber (Theorem 3c), with zero unproved steps.
- **Stage 4 (Cryptographic separations & standalone zero-float verification):**
  - Proved the continuous-space $\mathsf{NC}^0$-$\mathsf{OWF}$ separation against uniform-in-$N$ equilibrium LSI via exact Schur-test bound $C_{\mathrm{Schur}} = \frac{11251}{50}$, and worst-case $\mathsf{OWF}$-hardness of conditional backmapping in $\mathcal{V}_{\mathrm{rat}}(3, B_2)$ via 3-regular planar MIS with exact ratio $E_{\mathrm{HC}}(+,+)/E_F(-) > 11.5$ (Theorem 4).
  - Wrote `verify_certificate.py` (pure `int`/`Fraction`, zero floats, fail-closed under `-O`). Verified `python3 -I -B` exits `0` (**94** positive checks + **7** negative controls = **101/101**) and `python3 -I -B -O` exits `2`.

- **2026-12-28 — Revision 2 (response to maintainer review on issue #12169):**
  - The claims in Stage 3 and Stage 4 above about an $M$-scaling 2D Peierls collapse, a uniform-in-$N$ $\mathsf{NC}^0$-$\mathsf{OWF}$ separation, worst-case MIS hardness, and the absence of unproved steps are superseded by this entry. Those entries are kept as history.
  - Point 1: confirmed the shared-cage obstruction by exact arithmetic. Withdrew Theorem 3(3) and restricted Theorem 2(2) to local inequalities.
  - Point 2: confirmed the decoding failure at fixed $\sigma=\frac1{10}$. Replaced Theorem 4(1) by an explicit construction with $\sigma_n=\frac1{40n}$ and a written decoding proof. Its LSI constant depends on $n$; the uniform-in-$N$ claim is withdrawn.
  - Point 3: confirmed the stray interaction between a straight wire and an $x$-cage at distance $\frac13$. Withdrew Theorem 4(2).
  - Extended \`verify_certificate.py\`: **195** positive checks + **23** negative controls = **218/218**.

- **2026-12-29 — Revision 3 (response to the second maintainer review on issue #12169):**
  - The Stage 3 claim of an exponential fiber collapse in $c_4$ (Theorem 3a-3b) and the Revision 2 retention of Theorem 3(1)-(2) are superseded by this entry. Those entries are kept as history.
  - Point 1: confirmed $\Delta_{\mathrm{DW}} \approx 1.92 \times 10^{-11}$, not $> 1.919 \times 10^{-8}$. Corrected the decimal; no other statement used the larger value.
  - Point 2: confirmed by exact arithmetic that the $y$-flip changes $U_4$ for the maintainer's long-bond configuration, and that a spectator more than $8$ away interacts through a long bond. Withdrew the fiber-collapse claim of Theorem 3(1) and the open-ball extension of Theorem 3(2); Theorem 3(1) keeps only the local energy barrier.
  - Point 3: agreed that the former statement covered only densities at most $\frac{3}{256\pi}$ and had an unbounded prefactor; recorded this as part of the open problem.
  - Extended `verify_certificate.py`: **208** positive checks + **27** negative controls = **235/235**.
