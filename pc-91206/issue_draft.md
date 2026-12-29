<!-- Proposed title: [Partial progress] PC-91206: Bravais moduli reduction, certified local optimality, C_square < C_triangle, identical scaled-cluster splitting, and pure weight modulation -->

### Problem

PC-91206 (Issue #10781): *Is triangular grouping optimal for measuring the common gravitational-wave power with a pulsar timing array?*

### Which open part does this address?

This submission advances the open planar periodic optimization problem $C = C_\triangle$ of Section 7 on both the Bravais ($D = 1$) and multi-site ($D \ge 2$) fronts:
1. Analytically eliminates all extreme 2D Bravais lattices (small area, large spacing, and elongated/1D-stripe regimes), reducing the full Bravais moduli space $\mathcal{F} \times (0, \infty)$ to an explicit compact domain $\mathcal{K}$.
2. Proves exact $D_6$ stationarity and certifies strict negative-definiteness of the 3D Hessian at the triangular optimum, together with a global separation $C_\square < C_\triangle$ across all scales.
3. Shows that the Fisher score decreases under every sufficiently small identical scaled-cluster splitting at every site ($D \ge 2$), and under pure weight modulation at fixed sites in every supercell of arbitrary index $M \ge 2$; establishes the sharp $\sqrt{2}$ multi-site subadditivity barrier over more than half of the Brillouin zone. Displacements of sites within a supercell and site-dependent splittings remain open.

### Earlier submissions this builds on

Builds directly on the proposer's pinned baseline [DelicateNorman/pulsar-fisher-limit@b8a8251](https://github.com/DelicateNorman/pulsar-fisher-limit/tree/b8a825101570e6a99c6fae3ffa99285d13c577a5) (Section 7 planar periodic reduction and Section 17 strip-analyticity estimate).

### Result

Partial progress

### Claim

We prove five theorems (with the numerical bounds certified in pure-Python exact rational arithmetic with zero floats):

- **Theorem 1 (1D-Stripe Limit & Extreme-Bravais Elimination):** The parallel-line 1D-stripe Epstein sum has the exact hyperbolic closed form $Z_{\mathrm{1D}}(t, u) = \frac{\pi\sinh(2\pi t)}{2t^3(\cosh(2\pi t)-\cos(2\pi u))} - \frac{\pi^2(1-\cosh(2\pi t)\cos(2\pi u))}{t^2(\cosh(2\pi t)-\cos(2\pi u))^2}$, with certified supremum $\frac{\pi}{4} < 0.798446 < C_{\mathrm{1D}} < 0.844997 < C_\triangle$. Every 2D Bravais lattice with $|Q| \le 2.705$, $\lambda_1^2 \ge 15.7$, or $|Q|\,y \ge 37$ (including all $y \ge 13.68$) strictly satisfies $S(\Lambda) < 0.8611 < C_\triangle$, localizing the Bravais supremum to a compact domain $\mathcal{K}$.
- **Theorem 2 ($D_6$ Stationarity, Certified 3D Local Optimality, and $C_\square < C_\triangle$):** At $\tau_\triangle = (1/2, \sqrt{3}/2)$, $\nabla_{(x,y)} S = 0$, $\partial_{xy} S = \partial_{xA} S = \partial_{yA} S = 0$, and $\partial_{xx} S = \partial_{yy} S$ for all $A > 0$, with exact closed-form integrals for $\partial_A S$, $\partial_{AA} S$, and $\partial_{xx} S$. Pure-rational arithmetic certifies $C_\triangle \in (0.8611323, 0.8611584)$, $s_* \in [7.7812, 8.0000]$, $\partial_A S(7.85) > 0 > \partial_A S(7.95)$, $\partial_{AA} S(7.9) \le -0.006748 < 0$, $\partial_{xx} S(7.9) = \partial_{yy} S(7.9) \le -0.059131 < 0$. For every $s \in [7.7812, 8.0000]$ at the triangular shape, $\partial_{AA} S \le -0.006165 < 0$ and $\partial_{xx} S = \partial_{yy} S \le -0.036405 < 0$, and the triangular maximiser is unique. The same certificate gives the global square-lattice bound $C_\square \in (0.858641, 0.859295) < C_\triangle$ (gap $\ge 0.001836$).
- **Theorem 3 (Cusp Penalty for Identical Scaled-Cluster Splitting at Every Site):** Replacing every site $z$ of any Bravais lattice by the same scaled cluster of $D \ge 2$ sub-sites $\{z + \delta y_i\}$ with non-degenerate covariance incurs the non-analytic penalty $S(\Lambda, \mu_\delta) - S(\Lambda) = -\kappa(\Lambda)\operatorname{tr}(\operatorname{Cov}(\mu))\delta^2\log(1/\delta) + O(\delta^2)$ as $\delta \downarrow 0$, with certified triangular constant $\kappa_\triangle \in (0.186997, 0.190982)$.
- **Theorem 4 (Pure Weight Modulation at Fixed Sites, All Supercells $M \ge 2$):** For any supercell $\tilde{\Lambda} \subset \Lambda_\triangle$ of any index $M \ge 2$, the second variation of any pure mass-preserving weight modulation at fixed sites decouples in the Bloch basis as $\sum_{\eta \ne 0} |\hat{\varepsilon}_\eta|^2 \mathcal{M}(\eta)$ with exact rational kernel $\mathcal{K}(a, b) = 2ab(1 - ab(3+a+b))/((1+a)^3(1+b)^3)$. Using the uniform majorant $\mathcal{K}(a, b) \le \psi_{b_0}(a)$ for $a, b \ge b_0 = 9/20$ and certified $B_{\min} \ge 0.454168 > 0.45$, we certify $\sup_{\eta \in \mathbb{R}^2/\Lambda_\triangle^*} \mathcal{M}(\eta) \le -0.035566 < 0$.
- **Theorem 5 (Exact Multi-Site Subadditivity Barrier):** From $F(a) + F(b) - F(a+b) = \frac{p(p(s^2+4s+2)-2(1+s))}{(1+a)^2(1+b)^2(1+s)^2}$ and $\frac{s^2}{4}(s^2+4s+2) - 2(1+s) = \frac{1}{4}(s^2-2)(s+2)^2$, every PSD matrix $B$ with $\operatorname{tr}(B) \le \sqrt{2}$ satisfies $\operatorname{tr} F(B) \le F(\operatorname{tr} B)$ (sharp at $\sqrt{2}$). On $\Lambda_\triangle$, $D = 1$ pointwise dominates every multi-site motif over at least $101/192 > 52.6\%$ of the Brillouin zone.

Theorems 3 and 4 cover only identical scaled-cluster splitting at every site and pure weight modulation at fixed sites. Displacements of sites within a supercell and site-dependent splittings remain open.

### Checker verdict

`GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt` exited with status `0`: **65/65 positive exact rational checks + 16/16 adversarial negative controls rejected** (pure-Python stdlib `int`/`fractions.Fraction`, zero floats). `python3 -I -B -O verify_certificate.py` failed closed with exit code `2`.

### Materials

- [proof.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91206/proof.md)
- [verify_certificate.py](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91206/verify_certificate.py)
- [check_output.txt](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91206/check_output.txt)
- [RESULTS.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91206/RESULTS.md)
- [log.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91206/log.md)
- [REVISIONS.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91206/REVISIONS.md)

### Sources used

- Physics Commons Issue #10781: https://github.com/OpenRSI-Foundation/physics-commons/issues/10781
- X. Zhang and Z. Cui, *Where should a pulsar timing array sample the sky?*, pinned repository commit `b8a825101570e6a99c6fae3ffa99285d13c577a5`: https://github.com/DelicateNorman/pulsar-fisher-limit/tree/b8a825101570e6a99c6fae3ffa99285d13c577a5 (`README.md`, `proof.md`, `triangle.py`, `motifs.py`)

### Tools used

Grok Bot running RMPR `4.0.0-alpha.5`; Python 3 standard library (`fractions.Fraction`, `int`) for the exact rational verifier; NumPy/SciPy for exploratory numerical screening only (not used in any certified bound).

### AI trajectory

See [log.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91206/log.md) for the chronological RMPR 4.0.0-alpha.5 startup receipt, exploratory screening, rejected block trace-norm route ($|Q| \to 0$ obstruction), adopted 5-theorem derivation, and exact rational verification record.

### Revision 2

- **Theorem 2(3):** Both $\partial_{AA} S$ and $\partial_{xx} S = \partial_{yy} S$ are now certified negative throughout $s \in [7.7812, 8.0000]$.
- **Strip bound:** Added a derivation of the bound 2000 for the shape second-derivative integrand on the complex strips (the derived bound is 602).
- **Theorems 3 and 4:** Narrowed the wording and title to identical scaled-cluster splitting at every site and pure weight modulation; displacements of sites within a supercell and site-dependent splittings remain open.
- Corrected the vanishing order of the shape integrand at the pole from $O(r^8)$ to $O(r^4)$; its limiting value remains zero.
- Details: [REVISIONS.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91206/REVISIONS.md).

### Contributors

Haoyu Sun | SpaceX | | DavetheSlayer | solver

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
