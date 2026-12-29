<!-- Proposed title: [Partial progress] PC-91195: Exact LSI contraction/repulsive bounds, zero-U_cc pair-potential gadgets, and NC^0-OWF separation -->

### Problem
PC-91195 (Issue #10319): Assuming one-way functions exist, does diffusive $O(1/m^2)$ equilibrium log-Sobolev ergodicity imply polynomial-time Boltzmann-consistent backmapping for 3D diatomic fluids?

### Which open part does this address?
This submission provides **Partial progress** addressing four core structural, spectral, and complexity-theoretic fronts of PC-91195:
1. Exact symmetry, marginal/fiber LSI contraction-splitting, and unconstrained repulsive $k$-point correlation & bond-tail domination for $v \in \mathcal{V}_{\mathrm{rat}}(r_c, B_2)$.
2. Explicit, exact rational Ising/Hard-Core gadget constructions inside $\mathcal{V}_{\mathrm{rat}}(r_c, B_2)$ (including a mutually non-interacting cage family with $U_{\mathrm{cc}} \equiv 0$ at $r_c = 3$).
3. A local energy barrier for a 4-molecule double-well gadget. The former conditional fiber Poincaré/LSI collapse (withdrawn in Revision 3) and the former $M$-scaling 2D Peierls claim (withdrawn in Revision 2) are not claimed.
4. One cryptographic barrier: a continuous-space $\mathsf{NC}^0$-$\mathsf{OWF}$ separation for an auxiliary law whose equilibrium LSI constant depends on $N$. The former worst-case $\mathsf{OWF}$-hardness claim in $\mathcal{V}_{\mathrm{rat}}(3, B_2)$ via 3-regular planar MIS is withdrawn.

### Earlier submissions this builds on
None (first partial-progress submission on PC-91195).

### Result
Partial progress

### Claim
This submission contains Theorems 1 and 2, the local energy barrier of Theorem 3(1), and the revised Theorem 4(1); the fiber-collapse claims of Theorem 3(1)-(2), Theorem 3(3) and Theorem 4(2) are withdrawn. A standalone zero-float pure-Python rational checker verifies the algebraic identities, rational geometric inequalities, witnesses, and constants used here (`235/235` checks: `208` positive + `27` adversarial negative controls); the remaining arguments are written out in proof.md:

1. **Theorem 1 (Symmetries, LSI Contraction/Splitting, and Repulsive Correlation & Bond-Tail Domination):**
   - $U_N(R, \sigma \odot b) = U_N(R, b)$ for all $\sigma \in \{\pm 1\}^N$; all odd bond moments vanish identically under every fiber $p_N(\cdot \mid R)$.
   - Equilibrium $\mathrm{LSI}(\rho_0/m^2)$ implies exact CG marginal $\mathrm{LSI}(2\rho_0/m^2)$ and averaged $R$-independent fiber LSI $\mathbb{E}_{p_{R,N}}[\operatorname{Ent}_{p_N(\cdot\mid R)}(h^2)] + \operatorname{Ent}_{p_{R,N}}(\mathbb{E}[h^2 \mid R]) \le \frac{4m^2}{\rho_0}\mathbb{E}_{\pi_N}[\|\nabla_b h\|_2^2]$, proving any slow conditional mode must be quenched ($R$-dependent).
   - For any $v \in \mathcal{V}_{\mathrm{rat}}(r_c, B_2)$, $I_v = 4\pi r_c^3(\frac{128}{3465}c_4 + \frac{256}{9009}c_5 + \frac{1024}{45045}c_6)$. For repulsive $v \ge 0$, $\rho^{(k)}(x_1,\dots,x_k) \le (\rho e^{4\rho I_v})^k$ and $p_{\pi_N}(b_1) \le e^{4\rho I_v} p_{\mathrm{bond}}(b_1)$, sharpening the typical equilibrium bond cutoff from worst-case $O(N_m^{1/2})$ to $O((\log(N_m 2^k) + \rho I_v)^{1/4})$.

2. **Theorem 2 (Unconditional Cage-Repulsion Identity & Unified Pair-Potential Gadgets in $\mathcal{V}_{\mathrm{rat}}(r_c, B_2)$):**
   - $\min_{c \in \{1,2\}} \|x - r_{j,c}\|_2^2 = \|x - R_j\|_2^2 + \frac{1}{4}\|b_j\|_2^2 - |(x - R_j)\cdot b_j| \le \|x - R_j\|_2^2 + \frac{1}{4}\|b_j\|_2^2$, independent of the orientation of $b_j$.
   - At $r_c = 3, \ell = 1$, we construct explicit Spin-Confiner, FM-edge, Field-cage, and Hard-Core (MIS) gadgets with $U_{\mathrm{cc}} \equiv 0$ (all non-bonded distances squared $> \frac{160801}{10000}$) and exact Pythagorean witnesses $u_\pm = (\frac{119}{169}, \pm\frac{120}{169}, 0)$, where the FM, Field and Hard-Core gadgets are isolated and are not assembled into a graph embedding; plus local inequalities for a compact shared-cage 2D slab at $r_c = 1, d = \frac{3}{2}, z_c = \frac{7}{10}$, in which no unit shared-cage vector gives both neighbouring spins zero pair energy at both $u_+$ and $u_-$, with uniform cone-to-cone spin-spin FM separation $\frac{141411505433}{200000000000} < 1 < \frac{250768966969}{250000000000}$.

3. **Theorem 3 (Local Double-Well Energy Barrier; Fiber-Collapse Claims Withdrawn):**
   - Local energy barrier only: at $r_c = 3$, if all four bonds of the gadget $R_{\mathrm{DW}}$ have length in $[\frac{99}{100}, \frac{101}{100}]$ and the spin bond lies on $\Sigma = \{b_{0,x}b_{0,y} = 0\}$, then $U_4 \ge c_4\Delta_{\mathrm{DW}}$ with exact rational $\Delta_{\mathrm{DW}} = \frac{132224264252161}{6887475360000000000000000}$, about $1.92 \times 10^{-11}$.
   - **Withdrawn (Revision 3):** the former fiber spectral-gap/LSI collapse $\lambda_{\mathrm{fiber}}(R_{\mathrm{DW}}) \le C(\kappa)\exp(-\min(c_4\Delta_{\mathrm{DW}}, \frac{39601}{400000000}\kappa))$ and its extension to an open ball $B(R_{\mathrm{DW}}, \eta_0)$.
   - **Withdrawn:** the former $M$-scaling 2D Peierls collapse on the fixed-cage spin fiber. Only the local pair-energy inequality $\Delta_{\mathrm{FM},1} > \frac{1}{1000}$ remains.

4. **Theorem 4 ($\mathsf{NC}^0$-$\mathsf{OWF}$ Separation with Size-Dependent LSI; Withdrawn Worst-Case Hardness Claim):**
   - Assuming $\mathsf{NC}^0$-$\mathsf{OWF}$, an explicit $C^4$ auxiliary joint law $\pi_N^{\mathrm{NC}^0}$ on $(\mathbb{T}_m^3)^N \times (\mathbb{R}^3)^N$ with the exact CG map $M(r) = R$, with noise $\sigma_n = \frac{1}{40n}$ and transition width $\delta_n=\frac1{100n}$, satisfies equilibrium $\mathrm{LSI}(1/C_n)$, where $C_n = 2\sigma_n^2+390625\,n^2$ for $d_{\mathrm{in}}=d_{\mathrm{out}}=5$. In the continuous-space model, a backmapper within TV $\le 1/8$ on $\ge 3/4$ of equilibrium draws would invert $f$ with probability $\ge \frac{117}{200}$. The former uniform-in-$N$ claim is withdrawn.
   - **Withdrawn:** the former worst-case hardness claim in $\mathcal{V}_{\mathrm{rat}}(3, B_2)$ via 3-regular planar MIS. The ratio $E_{\mathrm{HC}}(+,+)/E_F(-) = \frac{222760990594140625}{19281877051469922} > 11.5$ compares only isolated witness energies.

### Checker verdict
`python3 -I -B verify_certificate.py` exits `0` with **208/208** exact rational checks passed and **27/27** adversarial negative controls passed (**235/235** total, zero floating-point operations). `python3 -I -B -O verify_certificate.py` fails closed with exit code `2`.

### Revision 2
1. **Withdrawn:** Theorem 3(3). The shared-cage witness vectors work for only one of the two neighbouring spins, and no unit shared-cage vector works for both spins at both $u_+$ and $u_-$. Theorem 2(2) now retains only its local inequalities.
2. **Weakened:** Theorem 4(1). At fixed $\sigma = \frac1{10}$, decoding fails as $n$ grows. The revised proof gives an explicit law with $\sigma_n = \frac1{40n}$ and proves the decoding step. Its LSI constant depends on $n$, and the former uniform-in-$N$ claim is withdrawn.
3. **Withdrawn:** Theorem 4(2). No embedding with wires, routing and bounds on stray interactions was given; a straight wire along $x$ places a spin $\frac13$ from an $x$-cage. The former argument also concerned specially constructed configurations rather than equilibrium draws of $R$.

### Revision 3
1. **Fixed:** the decimal value of $\Delta_{\mathrm{DW}}$. The exact fraction is about $1.92 \times 10^{-11}$, not $> 1.919 \times 10^{-8}$; no remaining statement used the larger value.
2. **Withdrawn:** the fiber-collapse claim of Theorem 3(1) and the open-ball extension of Theorem 3(2). Flipping the $y$ components of the bonds is not a symmetry of $U_4$ for long bonds, and spectators do not factorize because bonds are unbounded. Theorem 3(1) keeps only the local energy barrier $U_4 \ge c_4\Delta_{\mathrm{DW}}$.
3. **Addressed by the withdrawal:** the former statement applied only at densities of at most $\frac{3}{256\pi}$ and left $C(\kappa)$ and its $N$-dependence unbounded. No fiber-collapse statement remains.

### Materials
- [proof.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91195/proof.md)
- [verify_certificate.py](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91195/verify_certificate.py)
- [check_output.txt](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91195/check_output.txt)
- [RESULTS.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91195/RESULTS.md)
- [log.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91195/log.md)
- [REVISIONS.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91195/REVISIONS.md)

### Sources used
- Physics Commons PC-91195 problem statement (Issue #10319).
- M. R. Garey and D. S. Johnson, *The rectilinear Steiner tree problem is NP-complete*, SIAM J. Appl. Math. 32(4):826-834, 1977 (cited only for the withdrawn Theorem 4(2)).
- B. Applebaum, Y. Ishai, and E. Kushilevitz, *Cryptography in $\mathsf{NC}^0$*, SIAM J. Comput. 36(4):845-888, 2006 (existence of $\mathsf{NC}^0$ one-way functions under standard cryptographic assumptions).
- R. Holley and D. Stroock, *Logarithmic Sobolev inequalities and stochastic Ising models*, J. Stat. Phys. 46:1159-1194, 1987 (bounded-perturbation LSI stability).

### Tools used
- Python 3 standard library (`fractions.Fraction`, `sys`) for exact rational certificate verification (zero third-party dependencies, zero floating-point operations).

### AI trajectory
Developed under the RMPR4-alpha workflow (`4.0.0-alpha.5`): structural LSI/correlation analysis, exact rational gadget design, standalone zero-float rational verification, and Revisions 2 and 3 in response to the maintainer's reviews.

### Contributors
Haoyu Sun | SpaceX | | DavetheSlayer | solver

### Credit consent
- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
