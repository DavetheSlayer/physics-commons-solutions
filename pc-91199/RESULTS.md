# PC-91199 Results Summary

- **Problem:** PC-91199 (OpenRSI-Foundation/physics-commons#10747) -- *Does any finite network of three Fourier conductors attain the maximum thermal rectification ratio?*
- **Classification:** **Partial progress** (unconditional new structural theorems, exact spatial localization, differentiable-vertex decoupling with universal factor-8 rigidity, adjoint-harmonic sensitivity, interior-apex forbidden-triangle generalization, certified 6-rod rational witness, and Exact Conditional Reduction Theorem).

## Main Proved Theorems

1. **Theorem 1 (Exact Two-Valued Step-Potential Barrier & Spatial Localization):**
   - With $\Phi_a(u, v) = L_a(u) + 4 L_a(v)$ and thresholds $(84, 84, 21)$, every finite network whose free vertices lie in $S_- \cup S_+$ satisfies $I_+ / I_- \le 4$ (exact 3-line step-potential proof with $Z \in \{(1, 4), (0, 0)\}$).
   - Six full closed rectangles ($\overline{R_{11}}, \overline{R_{12}}, \overline{R_{21}}, \overline{R_{22}}, \overline{R_{23}}, \overline{R_{33}}$) and all knot lines except $(11/4, 3) \times \{1\}$ lie completely inside $S_- \cup S_+$. On $\overline{R_{22}}$, all three threshold curves coincide identically as $u + 4v = 9$.
   - The complement $[0, 3]^2 \setminus (S_- \cup S_+)$ is the disjoint union of exactly three polygons:
     - $W_{13} \subset R_{13}$: open triangle $(0, 129/64), (0, 3), (1, 2)$, exact area **63/128**;
     - $W_{32} \subset R_{32}$: open quadrilateral $(2, 7/4), (11/4, 1), (3, 1), (3, 111/64)$, exact area **59/128**;
     - $T_{31} \subset \overline{R_{31}}$: half-open triangle $(3, 0), (3, 1), (11/4, 1)$, exact area **1/8**.
   - Total mixed area is **69/64** out of 9 (**23/192**, approx. 11.98% of $[0, 3]^2$; **169/192**, approx. 88.02%, is certified $\le 4$). Every network with $R > 4$ must place at least one free vertex in $W_{13} \cup W_{32} \cup T_{31}$.

2. **Theorem 2 (Terminal-Incidence & Tight-Rod Corridor Rigidity):**
   - Complete $3 \times 3$ slope-ratio table with $\mathbb{Z}_3$ cyclic symmetry and universal off-diagonal contrast $\rho_{\max}/\rho_{\min} = 64$.
   - Every rod incident to $H = (3, 0)$ in a putative finite optimizer must be material $C$ (confined to $\mathcal{R}_C^+$, excluding $R_{12}, R_{13}, R_{23}$); every rod incident to $D = (0, 3)$ must be material $A$ or $B$ (never $C$); no direct $H$-$D$ rod can exist.

3. **Theorem 3 (Adjoint-Harmonic Sensitivity & Interior-Apex Forbidden Triangle):**
   - Exact first-order sensitivity $(d/d\epsilon)|_{\epsilon=0}(I_+ - R I_-) = (U_b(P) - U_b(Q)) \cdot (\Phi(P) - \Phi(Q))$ for knot-free networks using the unique harmonic adjoint $\Phi = (\phi^+, \phi^-)$, with affine interpolation along subdivided rods.
   - Generalizes the forbidden-triangle obstruction of Zhang-Cui [Section 10] from $W \in \{H, D\}$ to **any** vertex $W \in V$, forcing $Z(X_0) = Z(X_1) = Z(W)$ for every optimal dual $Z$.

4. **Theorem 4 (Differentiable-Vertex Decoupling & Universal Factor-8 Law):**
   - At any free vertex $X \in R_{ij}$ ($i \ne j$) where an optimal global dual $Z$ is differentiable:
     - If $DZ(X) = 0$, every neighbor $Y$ of $X$ satisfies $Z(Y) = Z(X)$.
     - If $DZ(X) \ne 0$, then $M_a(X) \ne 0$ for all $a$, $\dim \ker(M_a(X)) \le 1$, all $\rho_{\min}$-rods share one current ratio $r_{\min}(X)$, all $\rho_{\max}$-rods share one ratio $r_{\max}(X)$, whenever both are active with $F_u < 0, G_v < 0$ they satisfy the exact universal factor-8 law $|r_{\max}(X) / r_{\min}(X)| = \sqrt{64} = 8$, and Kirchhoff's laws force $J^+_{\min} = J^-_{\min} = J^+_{\max} = J^-_{\max} = 0$ (zero net mixing between $\rho_{\min}$- and $\rho_{\max}$-rods).
   - Consequently, every interior off-diagonal mixing vertex of a putative finite optimizer must be a non-differentiability point or critical point ($DZ = 0$) of every optimal global dual $Z$.

5. **Certified 6-Rod Rational Witness & Theorem 5 (Exact Conditional Reduction):**
   - Exact rational 6-rod bridge with $Q = (18/25, 21/10) \in W_{13}$ attaining $R_6 \ge 2150912 / 479025 \approx 4.49018736 > 4.49 > 4 = R_4$.
   - Exact Conditional Reduction Theorem pinpointing the exact remaining obstruction to settling finite attainment.

## Verification

- Verifier: verify_certificate.py (100% pure Python standard library: int and fractions.Fraction only, zero floating-point checks).
- Command: python3 -I -B verify_certificate.py > check_output.txt
- Result: **22/22 positive certificates passed, 14/14 adversarial negative controls passed (36/36 total)** in **5 ms**.
- Fail-closed check: python3 -I -B -O verify_certificate.py exits with code **2**.
