# PC-91230 Results Summary (Certified Partial Progress)

## Status
**Partial progress** (Revision 2, 2026-12-29) — four theorems under the stated hypotheses, with exact algebraic steps checked by a standalone pure-Python exact rational and 128-bit dyadic interval checker (`verify_certificate.py`: **311 exact checks + 13 adversarial negative controls**, zero floating-point operations).

## Earlier submissions and previously known results

- The proposal of Zhang and Cui (#10996) gave $B \le C_* < 3$, $D(K)^2 \le 11/3$ for constant-thickness prisms, and $D(K)^2 \le B^2$ for 3-segment tapered triangular prisms.
- [Qingyun Qian, #12089](https://github.com/OpenRSI-Foundation/physics-commons/issues/12089) (accepted), posted before this submission, already proved $R^2 \le \frac{27}{10}(1+3\delta^2)$ for a brightest view, and in particular $R^2 \le 27/10$ when the chord midpoint is affine ([pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/e034d9a1d4b1f9fb0b17bef49c5ef8f72118540e/problems/astrophysics/PC-091230-chord-envelope/proof.md), section "Curvature test"). The bound $D(K)^2 \le 27/10$ in Theorem 1(2) and the equatorial bound in Theorem 3 are **re-derivations of #12089**. The equality characterization for $(A_K(u)/V)^2 \le 9/40$ is recorded here in addition.
- [#12216](https://github.com/OpenRSI-Foundation/physics-commons/issues/12216) (DTitovAI, accepted), also posted earlier, states $R^2 \le B^2$ for the class of affine tapers over convex footprints with a transverse spanning chord described in that issue.

## Theorems under the stated hypotheses

1. **Theorem 1 (Sharp Berwald Projection-Area Bounds for Separable and Affine-Midpoint Directions):**
   - For every normalized convex body $K \subset \mathbb{R}^3$ ($C_K = I_3$, centroid $0$, volume $V$) and every **separable** direction $u \in S^2$ (admitting an affine separating plane $z_-(y) \le L(y) \le z_+(y)$ on $\operatorname{proj}_{u^\perp}(K)$):
     $$\left(\frac{A_K(u)}{V}\right)^2 \le \frac{27}{80} \quad (\text{sharp iff } K \text{ is a cone with base } \perp u),$$
     implying **$D(K)^2 < 81/20 = 4.05$** ($D(K) < 9/(2\sqrt{5}) \approx 2.012461$) whenever a maximizing direction is separable — closing **92.9%** of the squared-ratio gap between $B^2 \approx 3.66978$ and the proposer's universal ceiling $9$ ($C_* < 3$).
   - For every direction $u$ with **affine chord midpoint** $m_u$ (in particular, every reflection-symmetric direction across $u^\perp$):
     $$\left(\frac{A_K(u)}{V}\right)^2 \le \frac{9}{40} \quad (\text{sharp iff symmetric double cone}), \qquad D(K)^2 \le \frac{27}{10} = 2.70 < B^2.$$
     The bound $D(K)^2 \le 27/10$ applies when a maximizing direction has affine chord midpoint and re-derives #12089; the equality characterization for $(A_K(u)/V)^2$ is additional here.
   - **Exact necessity witness:** The regular tetrahedron along an edge-pair direction $(1, 1, -1)$ achieves $(A_K(u)/V)^2 = 9/20 > 27/80$, proving separability cannot be dropped.

2. **Theorem 2 (Complete Resolution of All Cones / Pyramids Over Arbitrary 2D Convex Bases):**
   - Every compact convex cone $K = \operatorname{conv}(D \times \{0\} \cup \{p\}) \subset \mathbb{R}^3$ over any compact convex planar base $D \subset \mathbb{R}^2$ with nonempty interior satisfies
     $$D(K)^2 \le \frac{21}{4} - \sqrt{3} \in [3.517949192431,\; 3.517949192432] < \frac{11}{3} < B^2.$$
   - Proved via sharp 1D/2D concave-density lemmas ($h_D(\nu) \ge \sqrt{2}$ and $\rho(0) \ge 1/\sqrt{12}$) and 64-cell exact 128-bit interval certification. Completes the cone companion to the proposer's constant-thickness prism theorem ($D^2 \le 11/3$), and resolves all 4-vertex simplices ($D^2 = 2$) and all 5-vertex quadrilateral pyramids ($D^2 \le 21/4 - \sqrt{3} < B^2$, with the square pyramid attaining $D^2 = 3$).

3. **Theorem 3 (Moment-Projection Bounds for Convex Bodies of Revolution):**
   - Every normalized convex body of revolution satisfies the six bounds
     $$4 \le r_{\max}^2 \le \frac{20}{3}, \qquad \frac{1}{\sqrt{12}} \le \frac{A_K(e_3)}{V} \le \sqrt{\frac{27}{80}}, \qquad \frac{1}{\pi} \le \frac{A_K(w)}{V} \le \sqrt{\frac{9}{40}},$$
     giving $D^2 \le 27/10 < B^2$ for equatorial maximizers (a re-derivation of a special case of #12089) and $D^2 < 81/20$ for axial maximizers.
   - Theorem 3 settles the conjectured bound $D(K)^2 \le B^2$ for a body of revolution only when a maximizing direction is equatorial. The axial estimate $D(K)^2 < 81/20$ lies above $B^2$ and does not prove the conjecture in that case. Oblique maximizing directions are not covered: already for the normalized right circular cylinder every maximizing direction is oblique, about 48 degrees from its axis.
   - The equatorial upper constant $\sqrt{9/40}$ is valid but is not attained by any body of revolution; the symmetric circular double cone attains $9/40$ along its axis, not equatorially. The earlier claim that all six constants are sharp is withdrawn; see `proof.md`, Remark 3.2.

4. **Theorem 4 (Exact 128-Bit Enclosure & Infinite-Dimensional First-Order Concave-Roof Rigidity of $K_0$):**
   - Certified enclosures: $t_0 \in [0.9315663321014221, 0.9315663321014222]$, $B^2 \in [3.6697804557139225, 3.6697804557139226]$, $B \in [1.9156671046175853, 1.9156671046175854]$.
   - Exact algebraic double-root factorization modulo $P_5(t)$: the 1D-averaged top-face tent variation $I_{\text{top}}(q) = (1 - q)^2(c_0(t_0) + c_1(t_0) q)$ satisfies $I_{\text{top}}(q) \le -\frac{7}{5}(1 - q)^2 < 0$ for all $q \in [0, 1)$, and $I_{\text{bot}}(q) < -\frac{7}{10}$ on all of $[0, 1]$. Thus no outward concave roof or floor perturbation over the base triangle $T$ (polyhedral or smooth) can increase $F_K(u_0)/F_K(v_0)$ at first order.

## What Remains Open
- Proving the conjectured bound $D(K)^2 \le B^2$ for bodies of revolution whose maximizing directions are axial or oblique. The optimal equatorial constant for $(A_K(w)/V)^2$ among bodies of revolution is also not determined here.
- Proving (or disproving) the global conjecture $D(K)^2 \le B^2$ for arbitrary non-separable 3D convex bodies $K$ (including non-prismatic bodies whose maximizing direction has a non-planar shadow boundary, such as general polytopes with $\ge 6$ vertices).
- Closing the remaining gap $B^2 \approx 3.6698 < 4.05$ for general separable maximizers and establishing a universal upper bound strictly below $C_* < 3$ without the separability assumption (numerical evidence suggests $(A_K(u)/V)^2 \le 9/20$ universally, which would give $C_*^2 < 27/5 = 5.4$).
