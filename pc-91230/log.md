# PC-91230 RMPR Research & Verification Log

- **Runtime:** `rmpr4-alpha` (`4.0.0-alpha.5`, `manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Problem:** PC-91230 (Issue #10996): *How large can an asteroid lightcurve amplitude be at equal equatorial moments of inertia?*
- **Workspace:** `/workspace/yang-mills/rmpr4/pc91230_work/`
- **Deliverable package:** `/workspace/yang-mills/rmpr4/pc91230/`

## Trajectory

1. **Initialization & Proposer Ingestion.** Loaded `rmpr4-alpha` runtime, initialized project in `/workspace/yang-mills/rmpr4/pc91230_work/`, and fetched the proposer's `proof.md` and `compare.py` (pinned commit `a775f4c956c05083e41dfe9d5f1089627cdab597`). Confirmed the affine reduction to spherical brightness ratio $D(K)$ of isotropic 3D convex bodies ($C_K = I_3$, centroid $0$) and verified the candidate maximizer $K_0$ achieves $B^2 \approx 3.6697804557$.

2. **Adversarial Counterexample Search & False-Positive Audit.**
   - Ran systematic numerical scans across classical solids, general 5-, 6-, 7-, 8-, and 10-vertex polytopes, 4-segment concave-height triangular prisms, quadrilateral-base prisms, asymmetric single-vertex additions, edge bevels, and 500 random single/double half-space cuts of $K_0$.
   - **Caught numerical artifact:** An optimizer on mirror-symmetric twisted 6-vertex polytopes briefly reported $3.67006 > B^2$ at `dy = -1.29e-4` due to coplanar-face merging tolerance `1 - 1e-8` merging two slightly bent side triangles. Immediate exact rational check via `proposer_compare.py` gave $3.66914865 < B^2$, and `dy = +-0.001` dropped $D^2$ linearly by $-0.00486$ (reflecting the sharp $n_{\text{side}} \cdot v_0 = 0$ kink).
   - Concluded that $K_0$ is strongly locally rigid and pivoted to proving sharp unconditional upper bounds and exact rigidity.

3. **Discovery & Adversarial Audit of Theorem 1 (Berwald Projection-Area Bounds).**
   - Derived the 2D Berwald bound $(A_K(u)/V)^2 \le 27/80$ (giving $D^2 < 81/20 = 4.05$) assuming an affine separating plane $z_- \le L \le z_+$, and $(A_K(u)/V)^2 \le 9/40$ ($D^2 \le 27/10$) for affine chord midpoint $m_u$.
   - **Caught false generality immediately:** Tested the regular tetrahedron along the edge-pair direction $(1, 1, -1)$ and found $(A_K(u)/V)^2 = 9/20 = 0.45 > 27/80$. Identified the exact geometric obstruction: the epigraph of $z_-$ and hypograph of $z_+$ intersect in $K$ rather than being disjoint, so Hahn-Banach does not produce a separating plane for non-planar shadow boundaries. Scoped Theorem 1 cleanly to separable and affine-midpoint directions, proved the exact 4-line algebraic reduction $\Phi(S, P_0) \le 27/80$, and kept the regular tetrahedron as an explicit necessity witness.

4. **Complete Resolution of All Cones (Theorem 2) and Bodies of Revolution (Theorem 3).**
   - Discovered the exact normalized cone formula $K = \operatorname{conv}(D \times \{0\} \cup \{(0,0,4)\})$ with $A_K(u) = \cos\theta \cdot \operatorname{area}(\operatorname{conv}(D \cup \{-4\tan\theta\,\omega\}))$.
   - Proved Lemma 2.1 ($h_D(\nu) \ge \sqrt{2}$) and Lemma 2.2 ($\rho(0) \ge 1/\sqrt{12}$ via the 6-line supporting-tangent-line identity $(3+y)^2(3-y) \ge 27$) completely from scratch.
   - Derived the 4-line convex-boundary upper bound $A_K(u)^2 \le (A - 2\sqrt{3})^2 + 96$ and the 3-branch lower bound, certifying $D(K)^2 \le 21/4 - \sqrt{3} \approx 3.51795 < 11/3 < B^2$ over all $A \in [6\sqrt{3}, 4\pi]$ via 64-cell 128-bit dyadic interval arithmetic.
   - Established the six sharp moment-projection bounds for all convex bodies of revolution (Theorem 3).

5. **Infinite-Dimensional Concave-Roof Rigidity of $K_0$ (Theorem 4).**
   - Computed the exact shape-derivative kernel $\Phi(x) = (u_0 \cdot x_w)^2 - (v_0 \cdot x_w)^2$ on the top and bottom faces of $K_0$ as exact rational functions in $\mathbb{Q}(t_0)$ without square roots.
   - Reduced arbitrary 2D concave roof/floor perturbations to 1D tent integrals $I_{\text{top}}(q), I_{\text{bot}}(q)$ by averaging along $\lambda_0 = \text{const}$.
   - Discovered and proved via exact polynomial remainder arithmetic in $\mathbb{Q}[t]$ that $I_{\text{top}}(1) \equiv I'_{\text{top}}(1) \equiv 0 \pmod{P_5(t)}$, factoring $I_{\text{top}}(q) = (1 - q)^2(c_0(t_0) + c_1(t_0) q) \le -\frac{7}{5}(1 - q)^2 < 0$ on $[0, 1)$, and certified $I_{\text{bot}}(q) < -\frac{7}{10}$ on 64 cells.

6. **Standalone Exact Verification & Hygiene Audit.**
   - Built `verify_certificate.py` (stdlib-only, zero floats, 128-bit outward-rounded dyadic intervals).
   - Verified `python3 -I -B verify_certificate.py` exits `0` in `0.06 s` with `286` exact checks + `8` adversarial negative controls passing; verified `python3 -I -B -O verify_certificate.py` fails closed with exit `2`.

## 2026-12-29 Revision 2

In response to the review by @Schuture on #12321. The entries above are retained as the history of the original submission; their attribution and scope wording is superseded by this revision.

1. **Fixed.** Opened accepted submission #12089 (Qingyun Qian) and its pinned proof. It was posted before this package and already proves $R^2 \le 27/10$ for a brightest view with affine chord midpoint. Presented Theorem 1(2) and the equatorial bound in Theorem 3 as re-derivations of #12089, noting the equality characterization for the projection-area bound as an addition. Updated the earlier submissions and previously known results, and also listed the earlier accepted submission #12216.
2. **Weakened.** Narrowed the claim about bodies of revolution in the proposed title, proof and summaries. Theorem 3 settles $D(K)^2 \le B^2$ only for an equatorial maximizing direction. The axial estimate $81/20$ exceeds $B^2$. The normalized cylinder has maximizing directions strictly between 47 and 48 degrees from its axis, with $\tan\theta = 2\sqrt{3}/\pi$.
3. **Additional correction.** Found that the equatorial upper constant $\sqrt{9/40}$ in Theorem 3 is not attained by any body of revolution. The circular double cone attains it axially; equatorially its squared ratio is $27/(20\pi^2)$. Withdrew the claim that all six constants in Theorem 3 are sharp for bodies of revolution (Remark 3.2); the inequality itself remains valid.
4. **Verification.** Added exact checks and negative controls; replaced `math.isqrt` with an exact integer Newton square root and removed unused imports. Result: 311 exact checks + 13 adversarial negative controls.
