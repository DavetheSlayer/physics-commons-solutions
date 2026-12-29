# RMPR4 Research Log -- PC-91199

## Startup & Provenance
- **Runtime:** RMPR4-alpha 4.0.0-alpha.5 (manifest sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627).
- **Workspace:** /workspace/yang-mills/rmpr4/pc91199/.
- **Primary sources opened and inspected:**
  1. /workspace/yang-mills/rmpr4/pc-91199_problem.md (GitHub Issue #10747).
  2. DelicateNorman/fourier-network-limit@32abbcb7bf6d7e14226aeba3c4c6fc2b6d914d7b: proof.md, README.md, log.md.
  3. DelicateNorman/thermal-bridge@e1b7d4fe5f91776499b8e0c31163b756741df710: proof.md.
  4. OpenRSI-Foundation/physics-commons issues #8500 and #9163 (review comments).

## Research Trajectory, Dead Ends, and Pivots

### Phase 1: Slope-Ratio Analysis & Discrete LP Exploration
- Computed the exact 3x3 slope-ratio table rho_a(i, j) = p_a(i)/q_a(j) in stretched coordinates [0, 3]^2 and noticed the Z_3 cyclic shift symmetry and universal off-diagonal contrast rho_max / rho_min = 64.
- Built exploratory primal-dual LPs (explore_lp.py, explore_colgen.py, explore_knots.py, explore_rects.py) to test which regions of [0, 3]^2 are necessary to beat R = 4.
- **Discovery 1:** On the knot grid K and on all grids avoiding R_13 U R_32 (tested up to n = 5/band, 166 vertices), the LP optimum remained identically R = 4.000000000000.
- **Dead end 1:** Attempted a 7-rectangle piecewise-constant dual (infeasible) and a 7-rectangle multiaffine (F(v), G(u)) dual (infeasible because of boundary jumps at (1, 2) and on R_31).
- **Pivot 1 (Breakthrough):** Inspected the feasible interval [F_min, F_max] of the s = 4 dual LP on [0, 3]^2 \ (R_13 U R_32) and saw F_max = 1 on S_- and F_min = 0 on S_+. This immediately revealed the 3-line **Two-Valued Step-Potential Barrier** Z in {(1, 4), (0, 0)} defined by Phi_a(u, v) = L_a(u) + 4 L_a(v) against thresholds (84, 84, 21), which unconditionally certifies R <= 4 on 169/192 (88.02%) of [0, 3]^2 and localizes all super-4 networks to the three exact polygons W_13 (area 63/128), W_32 (area 59/128), and T_31 (area 1/8).

### Phase 2: Small-Size Exploration & Adjoint Sensitivity
- Tested 2-free-vertex networks (including the 5-rod Wheatstone bridge and all 15 parallel rods on 4 vertices) via random search and differential evolution; none exceeded R = 4 (consistent with R_5 = 4 conjectured, while R_1 = 1 and R_2 = R_3 = R_4 = 4 are proved via the series-parallel bound of [3]).
- Constructed and exactly verified a 6-rod rational bridge exceeding 4.49 (R_6 >= 2150912/479025 approx. 4.49018736) with Q = (18/25, 21/10) in W_13.
- Derived the exact first-order sensitivity of I_+ - R I_- via the unique harmonic adjoint Phi = (phi^+, phi^-) for knot-free networks, showing exact affine interpolation along subdivided rods and generalizing Zhang-Cui Section 10 to arbitrary interior apices W.

### Phase 3: Attack on Unconditional Non-Attainment & Differentiable-Vertex Decoupling
- Attempted to rule out all finite networks unconditionally by testing local ray pairs P_1(t), P_2(s) around a putative free vertex X in R_{ij}.
- **Dead end 2:** Without differentiability of Z at X, local kinks with p > t and increasing F-slope (beta >= alpha) satisfy the local pairwise inequalities B_a >= 0, so a local ray test alone does not rule out non-smooth kinks.
- **Pivot 2 (Breakthrough):** Analyzed any point X in R_{ij} (i != j) where an optimal global dual Z is differentiable. Proved via Tight-Rod Interpolation that zeta_e = DZ(X) xi_e is forced, that DZ(X) != 0 implies M_a(X) != 0 and dim ker(M_a(X)) <= 1 for all a, that active rho_min and rho_max rods satisfy the exact universal factor-8 law |r_max(X) / r_min(X)| = sqrt(64) = 8, and that Kirchhoff's balances force J^+_min = J^-_min = J^+_max = J^-_max = 0 (complete decoupling, zero net mixing).
- Honest classification: **Partial progress** (unconditional Theorems 1-4 + Exact Conditional Reduction Theorem 5), because an optimal dual Z from Tychonoff compactness need not be differentiable at mixing vertices.

## Verification Log
- Built pure-Python exact rational verifier verify_certificate.py (int + fractions.Fraction only, zero floats, fail-closed under -O).
- Executed python3 -I -B verify_certificate.py > check_output.txt: 22/22 positive certificates passed, 14/14 adversarial negative controls passed (36/36 total) in 5 ms.
- Executed python3 -I -B -O verify_certificate.py: exited with code 2 (fail-closed confirmed).
- Removed all exploratory scratch scripts and __pycache__ and verified clean 6-file UTF-8 hygiene.

## Revision 2 (2026-12-28)

Answer to the maintainer's review of 2026-12-28 (issue #11442, Schuture).

- **Point 1 (Theorem 5):** checked; the statement was an if-and-only-if whose converse was never proved, used N both for the given network and for the one asserted to exist, and did not name the dual for tightness. No check in the verifier tested it. Withdrawn as a theorem; replaced by Remark 5 (proof.md, Section 7), a list of necessary conditions with the dual set Z fixed at s = R_*, alongside the tight-rod criterion of Zhang-Cui [1, Section 6]. Sufficiency is not claimed.
- **Point 2 (6-rod witness):** opened DelicateNorman/thermal-bridge@e1b7d4fe5f91776499b8e0c31163b756741df710, proof.md Section 5, and re-derived its six-rod bridge in exact arithmetic: same connections and materials as ours (HP C, PD B, PQ C, HJ C, JQ A, QD A), totals 12019756/1762475 and 2676103/1762475, ratio 12019756/2676103 > 2150912/479025 (difference 1701561964/1281920239575). Also noticed that our witness is the instance M = N = 1 of DelicateNorman/fourier-network-limit@32abbcb7bf6d7e14226aeba3c4c6fc2b6d914d7b, proof.md Sections 12-14 (the verifier now checks that the closed totals of Section 14 reproduce our ratio). The witness is removed from the list of results and kept only as an illustration of Theorem 1; both bridges have Q in W_13.
- **Verifier:** removed the time import and runtime output; POS-14 now asserts the exact ratio 2150912/479025; added POS-23 (Zhang-Cui bridge), POS-24 (Remark 5 conditions on both bridges), NEG-15 (our witness is not a record), NEG-16 (conditions 1-2 do not imply attainment), NEG-17 (corrupted Zhang-Cui weight). Result 24/24 positive, 17/17 negative (41/41); rerun byte-identical; python3 -O exits 2.
- **Wording:** "five unconditional ... theorems" replaced by "four structural theorems" (Theorem 4 is conditional on differentiability of the dual); "Exact Conditional Reduction" removed. Theorems 1-4 are unchanged and were not re-audited in this revision.
