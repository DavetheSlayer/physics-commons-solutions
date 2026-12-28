# PC-91230 Results Summary (Certified Partial Progress)

## Status
**Partial progress** — four unconditional theorems proved and verified by a standalone pure-Python exact rational and 128-bit dyadic interval checker (`verify_certificate.py`: **286 exact checks + 8 adversarial negative controls**, runtime **0.06 s**, zero floating-point operations).

## Proved Unconditional Theorems

1. **Theorem 1 (Sharp Berwald Projection-Area Bounds for Separable and Affine-Midpoint Directions):**
   - For every normalized convex body $K \subset \mathbb{R}^3$ ($C_K = I_3$, centroid $0$, volume $V$) and every **separable** direction $u \in S^2$ (admitting an affine separating plane $z_-(y) \le L(y) \le z_+(y)$ on $\operatorname{proj}_{u^\perp}(K)$):
     $$\left(\frac{A_K(u)}{V}\right)^2 \le \frac{27}{80} \quad (\text{sharp iff } K \text{ is a cone with base } \perp u),$$
     implying **$D(K)^2 < 81/20 = 4.05$** ($D(K) < 9/(2\sqrt{5}) \approx 2.012461$) whenever a maximizing direction is separable — closing **92.9%** of the squared-ratio gap between $B^2 \approx 3.66978$ and the proposer's universal ceiling $9$ ($C_* < 3$).
   - For every direction $u$ with **affine chord midpoint** $m_u$ (in particular, every reflection-symmetric direction across $u^\perp$):
     $$\left(\frac{A_K(u)}{V}\right)^2 \le \frac{9}{40} \quad (\text{sharp iff symmetric double cone}), \qquad D(K)^2 \le \frac{27}{10} = 2.70 < B^2.$$
   - **Exact necessity witness:** The regular tetrahedron along an edge-pair direction $(1, 1, -1)$ achieves $(A_K(u)/V)^2 = 9/20 > 27/80$, proving separability cannot be dropped.

2. **Theorem 2 (Complete Unconditional Resolution of All Cones / Pyramids Over Arbitrary 2D Convex Bases):**
   - Every compact convex cone $K = \operatorname{conv}(D \times \{0\} \cup \{p\}) \subset \mathbb{R}^3$ over any compact convex planar base $D \subset \mathbb{R}^2$ with nonempty interior satisfies
     $$D(K)^2 \le \frac{21}{4} - \sqrt{3} \in [3.517949192431,\; 3.517949192432] < \frac{11}{3} < B^2.$$
   - Proved completely from scratch via sharp 1D/2D concave-density lemmas ($h_D(\nu) \ge \sqrt{2}$ and $\rho(0) \ge 1/\sqrt{12}$) and 64-cell exact 128-bit interval certification. Completes the cone companion to the proposer's constant-thickness prism theorem ($D^2 \le 11/3$), and resolves all 4-vertex simplices ($D^2 = 2$) and all 5-vertex quadrilateral pyramids ($D^2 \le 21/4 - \sqrt{3} < B^2$, with the square pyramid attaining $D^2 = 3$).

3. **Theorem 3 (Sharp Moment-Projection Bounds for All Convex Bodies of Revolution):**
   - Every normalized convex body of revolution satisfies the six sharp bounds
     $$4 \le r_{\max}^2 \le \frac{20}{3}, \qquad \frac{1}{\sqrt{12}} \le \frac{A_K(e_3)}{V} \le \sqrt{\frac{27}{80}}, \qquad \frac{1}{\pi} \le \frac{A_K(w)}{V} \le \sqrt{\frac{9}{40}},$$
     resolving all bodies of revolution with equatorial maximizer ($D^2 \le 27/10 < B^2$) and bounding all those with axial maximizer ($D^2 < 81/20$).

4. **Theorem 4 (Exact 128-Bit Enclosure & Infinite-Dimensional First-Order Concave-Roof Rigidity of $K_0$):**
   - Certified enclosures: $t_0 \in [0.9315663321014221, 0.9315663321014222]$, $B^2 \in [3.6697804557139225, 3.6697804557139226]$, $B \in [1.9156671046175853, 1.9156671046175854]$.
   - Exact algebraic double-root factorization modulo $P_5(t)$: the 1D-averaged top-face tent variation $I_{\text{top}}(q) = (1 - q)^2(c_0(t_0) + c_1(t_0) q)$ satisfies $I_{\text{top}}(q) \le -\frac{7}{5}(1 - q)^2 < 0$ for all $q \in [0, 1)$, and $I_{\text{bot}}(q) < -\frac{7}{10}$ on all of $[0, 1]$. Thus no outward concave roof or floor perturbation over the base triangle $T$ (polyhedral or smooth) can increase $F_K(u_0)/F_K(v_0)$ at first order.

## What Remains Open
- Proving (or disproving) the global conjecture $D(K)^2 \le B^2$ for arbitrary non-separable 3D convex bodies $K$ (including non-prismatic bodies whose maximizing direction has a non-planar shadow boundary, such as general polytopes with $\ge 6$ vertices).
- Closing the remaining gap $B^2 \approx 3.6698 < 4.05$ for general separable maximizers and establishing a universal upper bound strictly below $C_* < 3$ without the separability assumption (numerical evidence suggests $(A_K(u)/V)^2 \le 9/20$ universally, which would give $C_*^2 < 27/5 = 5.4$).
