# RMPR 4.0.0-alpha.5 Research and Verification Log — PC-91206

## Startup Receipt
- **Runtime:** RMPR `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Project directory:** `/workspace/yang-mills/rmpr4/pc91206_work/`
- **Deliverables directory:** `/workspace/yang-mills/rmpr4/pc91206/`
- **Source policy:** `literature_enabled` (owner default); opened Physics Commons Issue #10781 and Zhang & Cui's pinned repository commit `b8a825101570e6a99c6fae3ffa99285d13c577a5` (`README.md`, `proof.md`, `triangle.py`, `motifs.py`).

## Chronological Research Trajectory

1. **Baseline inspection & disproof screening:**
   - Read the full problem statement and Zhang & Cui's pinned `proof.md`, `motifs.py`, and `triangle.py`.
   - Ran global numerical optimizations (`explore.py`, `search2.py`) over $D = 1$ Bravais lattices and $D = 2, 3, 4$ multi-site motifs with free lattice shapes and unequal weights. All multi-site runs collapsed toward $D = 1$ (single-site Bravais), and all local perturbations of the triangular lattice strictly decreased the score.

2. **Route exploration & obstruction diagnosis:**
   - **Rejected route (global universal upper bound below $1/2 + \pi/8$ via block trace-norm perturbation):** Attempted to lower-bound the combined Jensen + gap deficit $\Delta_{\mathrm{Jensen}} + \Delta_{\mathrm{gap}}$ via $I \oplus O$ block pinching and trace-norm perturbation. Diagnosed a genuine $|Q| \to 0$ scaling obstruction: at $R = 1$, $n_{I_1}$ loses $3/4 - \pi/8 \approx 0.3573 > 1/2 - \pi/8 \approx 0.1073$, while on an annulus $r \le |x| < 1$, $\operatorname{rank}(A_2) \sim \pi(1-r^2)/|Q| \to \infty$ prevents bounding $\|C\|_1$ by $\|C\|_F$ uniformly as $|Q| \to 0$. Recorded and pivoted cleanly.
   - **Adopted route (5-theorem structural & certified program):**
     - Derived the exact hyperbolic 1D-stripe Epstein sum $Z_{\mathrm{1D}}(t, u)$ and the 3-line analytical tail bound $S(\Lambda) \le C_{\mathrm{1D}} + 16/(27 A y)$ eliminating all elongated Bravais lattices, combining with rank and Voronoi-disk bounds to reduce $\mathcal{F} \times (0, \infty)$ to a compact domain $\mathcal{K}$ (Theorem 1).
     - Derived exact $D_6$ stationarity and closed-form scale/shape derivatives ($\partial_A S$, $\partial_{AA} S$, $\partial_{xx} S = \partial_{yy} S$), certified strict 3D negative-definiteness of the Hessian at the triangular optimum, and certified the first global strict separation $C_\square < C_\triangle$ across all scales (Theorem 2).
     - Discovered and proved the universal non-analytic $-\kappa(\Lambda) \operatorname{tr}(\operatorname{Cov}(\mu)) \delta^2 \log(1/\delta)$ site-splitting cusp penalty for all Bravais lattices and all $D \ge 2$ clusters, driven by $F'(0) = 0 < F'(Z(\xi))$ (Theorem 3).
     - Derived the exact Bloch-diagonalized supercell mass-modulation second variation $\mathcal{M}(\eta)$ for all supercells $M \ge 2$ simultaneously, discovered the exact rational kernel $\mathcal{K}(a, b) = 2ab(1 - ab(3+a+b))/((1+a)^3(1+b)^3)$ and uniform majorant $\psi_{b_0}(a)$, and certified $\sup_\eta \mathcal{M}(\eta) \le -0.035566 < 0$ (Theorem 4).
     - Proved the exact algebraic subadditivity identity for $F(a) + F(b) - F(a+b)$ with sharp threshold $\sqrt{2}$ and certified $> 52.6\%$ Brillouin-zone pointwise dominance of $D = 1$ over all $D \ge 2$ motifs on $\Lambda_\triangle$ (Theorem 5).

3. **Pure-Python exact rational certification:**
   - Implemented `verify_certificate.py` using strictly `int` and `fractions.Fraction` (zero floats) with fail-closed `-O` guard (exit code `2`).
   - Verified `python3 -I -B verify_certificate.py > check_output.txt` exits with code `0` (48/48 positive exact rational checks + 8/8 adversarial negative controls rejected in ~6.5 s).
   - Verified `python3 -I -B -O verify_certificate.py` exits with code `2`.
   - Verified zero tabs, zero guillemets, and exact 6-file cleanliness in `/workspace/yang-mills/rmpr4/pc91206/`.

## 2026-12-28 Revision 2

- Startup receipt: RMPR 4.0.0-alpha.5, manifest_sha256 daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627; hostile verification pass on the existing package in /workspace/yang-mills/rmpr4/revisions/pc-91206/. No new project initialised. Reopened Zhang and Cui's pinned proof (commit b8a825101570e6a99c6fae3ffa99285d13c577a5), Sections 2, 17 and 18.
- Confirmed the gap in Theorem 2(3): the second derivatives had been checked only at sampled scales. Added an exact Bernstein-based certificate covering every $s\in[7.7812,8.0000]$.
- Derived the strip bound for the shape second derivative. Found that $Z_x/Z$ and $Z_{xx}/Z$ are unbounded near complex zeros of the continued squared distance; used ratio bounds away from the lattice and cancelled expressions near it.
- Narrowed the wording for Theorems 3 and 4 to identical scaled-cluster splitting at every site and pure weight modulation.
- Corrected the vanishing order at the real pole from $O(r^8)$ to $O(r^4)$.
- Regenerated check_output.txt without timing output: 65/65 positive exact rational checks and 16/16 negative controls rejected. See REVISIONS.md.
