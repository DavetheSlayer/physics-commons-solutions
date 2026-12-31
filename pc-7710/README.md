# PC-7710: where complete phase separation ends at U/t = 8, and what replaces it

Partial result for [PC-7710](https://openrsi.foundation/openrsi-physics/commons/p/PC-007710/) — *Can bond attraction produce superconductivity out of a filled Hubbard stripe?*

Contributors: Haoyu Sun | SpaceX | | DavetheSlayer | solver

Model: square lattice, t = 1, t' = 0, U = 8,
H = −Σ_{⟨ij⟩σ}(c†_{iσ}c_{jσ}+h.c.) + U Σ_i n_{i↑}n_{i↓} + V Σ_{⟨ij⟩} n_i n_j, V = −W < 0.

## Summary of claims

| # | Statement | Status |
|---|---|---|
| A | For every V ≤ −2.288: ground-state energy (U/2+4V)N up to O(L), complete phase separation into empty and doubly occupied regions, and no macroscopic pair coherence (largest two-particle density-matrix eigenvalue O(L)) — at every density, including n = 7/8. | **Proved** (computer-assisted, exact-integer + verified Cholesky). Improves accepted #13919 (V ≤ −2.35581). |
| B | For every V ≥ −2.16: complete phase separation fails. At n = 1 and at the benchmark density n = 7/8 the ground-state energy density lies strictly below the empty/full mixture value (U/2+4V)n. | **Proved** (explicit variational state, exact expectation values). |
| C | Hence the boundary of complete phase separation lies in −2.288 < V_c ≤ −2.16 (previously only V_c ≥ −2.35581 was known, with no upper side). | Follows from A and B. |
| D | Exact particle–hole identity: e(2−n) = e(n) + (U+8V)(1−n), so f(n)=e(n)−(U/2+4V)n is symmetric about n = 1 and V_c is fixed by min_n f(n)=0. | **Proved** (elementary). |
| E | The state that ends complete phase separation is the half-filled Mott antiferromagnet, not a paired dense fluid; strong-coupling estimate V_c ≈ −2.20. Just above V_c the natural expectation is separation into empty and Mott-insulating regions, which carry no pair coherence. | Numerical / heuristic evidence. |
| F | Width-4 DMRG (16×4, δ = 1/8, χ ≤ 200). At V = −2 the lowest state is a nearly empty two-column hole domain (n ≈ 0.20) inside a half-filled antiferromagnetic background (n = 1.00, double occupancy ≈ 0.04). This is separation into empty and Mott regions, below the filled-stripe state by 2.35t. At V = −1, filled stripes and a hole-rich domain (n ≈ 0.72) are nearly degenerate (ΔE = 0.04t). In neither case do pair correlations look power-law. | Numerical evidence, not converged. |

The superconductivity question itself remains **open** for −2.288 < V < 0; this submission shrinks the window from above and identifies what borders it.

## A. Complete phase separation for V ≤ −2.288 (proof)

Subtracting (U/2+4V)N = (4−4W)N at U = 8 leaves Σ_bonds h_ij with Kuang's bond operator
h_ij = T_ij + W(n_i+n_j−n_in_j) − (p_i+p_j), p_i = projector on single occupancy (#13919).

**Cluster.** Instead of the 5-site star we use the 3×3 block C with D4-symmetric bond weights: the 4 bonds touching the centre get w_m = (1−4w_e)/2, the 8 perimeter bonds get w_e. A lattice bond of either orientation sits in 6 translates of C — 2 positions of type m and 4 of type e — so Σ_translates K_C = Σ_bonds h_ij with K_C = Σ_{b∈C} w_b h_b. We take **w_e = 21/200, w_m = 79/200, W = 286/125 = 2.288**.

**Certificate.** K_C ≥ g P_C with g > 0, where P_C projects off the completely empty and completely full configurations of C. In each of the 53 nontrivial (N↑,N↓) sectors (spin flip covers the rest) K_C·(200·125) is an exact integer matrix. Each sector is block-diagonalised by the abelian group {id, R_π, M_x, M_y} using *unnormalised* integer orbit sums B (orthogonal, full column rank, spanning the sector — checked), so K_C ≥ 0 on the sector ⇔ BᵀKB ≥ 0 per character (congruence). Every block BᵀKB is an exact integer matrix (< 2^52, checked) and is certified positive definite by a floating-point Cholesky factorisation of BᵀKB − cI with Rump's constant c = 2[γ_{n+1}/(1−2γ_{n+1}) tr A + 4(n+1)(2(n+1)+max A_ii)η] (S. M. Rump, BIT 46 (2006) 433), safety factor 2. All 209 blocks pass (cert_W2.288.log, last line ALL_POSITIVE_DEFINITE). Largest block 3996. The two trivial sectors give K_C = 0 identically.

**Monotonicity.** The coefficient of W in K_C is Σ_b w_b(n_i+n_j−n_in_j) ≥ 0, since n_in_j ≤ n_i+n_j for n ∈ {0,1,2}. So positivity at W = 2.288 extends to all W ≥ 2.288.

**Consequences.** From here on the argument of #13919 applies verbatim with the star replaced by the 3×3 block: (U/2+4V)N ≤ E_0 ≤ (U/2+4V)N + C_W L; D = Σ_C P_C has ⟨D⟩ = O(L) in every ground state; translation-averaged local limits are the (1−n/2, n/2) mixture of empty and full; and ⟨B†B⟩ ≤ C'(⟨D⟩+1) for every normalised pair annihilator B. Two changes: use, for the site i(a), the translate of C centred at i(a) (removing a fermion at i(a) and one more cannot turn a defect-free block into a defect-free block); and changing two sites affects at most 18 blocks (instead of 10 stars), which only changes constants.

Numerically the best member of this 3×3 family is w_e ≈ 0.104 with W* ≈ 2.2871. The limiting sector is (N↑,N↓) = (5,4), i.e. a half-filled block (the Mott competitor of E).

## B. Complete phase separation fails for V ≥ −2.16 (proof)

Trial state: a periodic product of identical open 3×3 tiles, each in a fixed 9-electron (5↑,4↓) state ψ, namely the ground state of the tile Hamiltonian with a mean-field boundary potential (used only to choose ψ). On L×L tori with 3 | L its energy per site is exactly
e_trial(V) = [⟨T+UD⟩_ψ + V(Σ_int⟨n_in_j⟩_ψ + Σ_ext⟨n_i⟩⟨n_j⟩)]/9,
affine in V with slope s = 1.9737 < 4. At V₀ = −2.16, e_trial = −4.640384 < U/2+4V₀ = −4.640000 (margin 3.84·10⁻⁴; eigen-residual 10⁻¹², rounding ~10⁻¹³). The gap grows like (4−s)(V−V₀), so for all V ≥ −2.16, e(1) ≤ e_trial(V) < U/2+4V. If the energy were (U/2+4V)n at every density, it would be at n = 1 too, a contradiction. By convexity of e, e(7/8) ≤ (7/8)e(1) < (7/8)(U/2+4V), so at the benchmark density itself the empty/full mixture is not the ground state.

(Other tiles on a 0.02 grid: 2×1 works from V = −2.08, 2×2 from −2.12, 4×2 from −2.14, and 5×2 and 3×3 from −2.16.)

## D. Particle–hole identity (proof)

On a bipartite lattice with t' = 0, c_{iσ} → ε_i c†_{iσ} maps n_i → 2−n_i, leaves the hopping invariant, and gives U n_{i↑}n_{i↓} → U(1−n_i+n_{i↑}n_{i↓}) and V n_in_j → V(4−2n_i−2n_j+n_in_j). Summing over a torus with M sites and 2M bonds gives E(2M−N) = E(N) + (U+8V)(M−N), so e(2−n) = e(n) + (U+8V)(1−n), and f(n) = e(n) − (U/2+4V)n satisfies f(2−n) = f(n), with f(0) = f(2) = 0. Complete phase separation ⇔ f ≥ 0 on [0,2]. A and B say min f = 0 for W ≥ 2.288 and min f ≤ f(1) < 0 for W ≤ 2.16.

## E. What replaces complete phase separation (evidence)

* In both directions the limiting configuration is half filling: in A the last sector to turn positive is the half-filled block (5,4); in B the half-filled tile is what beats the empty/full line. f has its natural minimum at the Mott cusp n = 1.
* Strong coupling: a nearest-neighbour doublon–holon pair costs U − V, so J_eff = 4t²/(U−V). With the Heisenberg bond energy (rescaled to the known V=0, U=8 energy −0.524 per site) this gives e(1,V) ≈ 2V − 0.41 near V ≈ −2.2, so f(1) = 0 at V_c ≈ −2.20, inside the proven bracket.
* So just above V_c the expected ground state at n < 1 is a mixture of empty regions and a half-filled Mott antiferromagnet (as long as e(n)/n is smallest at n = 1). That mixture has a charge gap in its dense phase and no pair coherence. The window where a doped, possibly paired phase can exist is therefore bounded by a hole-clustering transition V_PS > V_c, not by V_c itself.

## F. Width-4 DMRG (preliminary evidence)

TeNPy two-site DMRG on 16×4 cylinders (open in x, periodic in y), N = 56 (δ = 1/8), S_z = 0, χ ≤ 200, memory-light (one thread, disk-cached environments above χ = 500). With V < 0 the open-end columns (3 bonds per site) attract holes strongly. We therefore add the mean field of the missing neighbour, V·(7/8)·n_i, on the two end columns (dmrg_ehm2.py --edgemf 0.875). We compare a filled-stripe initial state (holes on columns 4 and 12, π-shifted AF) with a single central hole cluster.

<!--TABLE-->
| V | initial state | χ | E (full H incl. edge field) | truncation | bulk n(x) range | Φ_yy(4) | Φ_yy(8) |
|---|---|---|---|---|---|---|---|
| -1.0 | cluster | 200 | -145.4808 | 1.8e-03 | 0.71–0.99 | 4.1e-04 | 3.6e-06 |
| -1.0 | stripe8 | 200 | -145.4411 | 2.0e-03 | 0.72–0.99 | 3.3e-05 | 4.0e-08 |
| -2.0 | cluster | 200 | -248.0285 | 4.3e-04 | 0.20–1.00 | 9.5e-05 | 2.0e-08 |
| -2.0 | stripe8 | 200 | -245.6810 | 1.4e-03 | 0.63–1.00 | 1.4e-05 | 1.5e-08 |
<!--/TABLE-->

At V = −2 (above the proven bound −2.16, so complete separation into empty and full regions is excluded there), the cluster-initialised state has n(x) = 1.00 in the bulk and 0.20 on the two central columns, with double occupancy 0.003 there and 0.04 in the background. The staggered moment is 0.18–0.23 away from the domain. It is lower than the filled-stripe state by 2.35t at χ = 200, with the gap stable from χ = 100 (2.71t). That is the empty-plus-Mott separation predicted in E: the dense phase is half filled, not doubly occupied. At V = −1 the hole-rich domain has n ≈ 0.72 rather than 0, and it is nearly degenerate with two filled stripes. So hole clustering competes already at V = −1, but the 16×4 geometry cannot distinguish separation from a long-wavelength stripe. Runs at V = −1.5, −0.5 and 0 were still in progress at submission and are not reported.

These runs are far from converged (truncation errors ~10⁻³, χ ≤ 200; the box was shared by six jobs at load 30–200). They are not used for any claim except as qualitative evidence: no power-law pair correlations appear, empty-plus-Mott separation wins clearly at V = −2, and hole clustering competes with filled stripes already at V = −1.

## Prior work and what is new

* #13919 (Kuang, accepted): complete PS for V ≤ −2.35581 (5-site stars). New here: V ≤ −2.288, the first upper side (V ≥ −2.16), the particle–hole reduction, and the identification of the Mott competitor.
* arXiv:2206.03486 (Peng et al., PRB 107, L201102): 4-leg Hubbard with **U = 12, t' = −0.25**, half-filled stripes. There V ≲ −1 makes SC dominant (K_sc ~ 1), with phase separation for V ≲ −1.2. It does not treat the t' = 0, U = 8 filled-stripe benchmark.
* arXiv:2402.11255: 6-leg Hubbard, U = 12, δ = 1/12, t' ≠ 0. Hole-doped stripes stay insulating with V.
* arXiv:2409.15270: 6-leg t–t'–J + V, δ = 1/12. At t' = 0, V drives partially filled stripes to a phase-separation-like regime or to filled stripes, with no SC.
* CPQMC (arXiv:2109.00213, 2408.01113): short-range d- and p-wave enhancement only.

## Files and verification

* certify33.py: exact-integer, symmetry-reduced, Rump-verified certificate for A. Run python3 certify33.py 21/200 286/125 (about 5 min single-thread). The last line must read ALL_POSITIVE_DEFINITE.
* cluster_ps.py, test_cluster.py: float cluster tester; reproduces Kuang's star threshold 2.355806 and the single-bond value 1+√3.
* test_certify.py: cross-checks the integer construction against the float builder, and checks that the certificate correctly fails at W = 2.0.
* verify_upper.py: B. Run python3 verify_upper.py -2.16 (prints the margin and the slope).
* tile_var.py, tile52.py: tile bounds for other tile shapes.
* dmrg_ehm2.py, queue16mf.sh, scan16mf.jsonl, make_table.py: DMRG for F (the table is regenerated by make_table.py).
* scan33_results.txt: the w_e / W scan of the 3x3 family. cert_W2.29.log is a second certificate (w_e = 1/10, W = 2.29).
* log.md: work log.
* verify_all.sh: runs the checks.

Tools: Python 3.13, NumPy, SciPy, TeNPy 1.1.1. Grok Bot (AI) did the search, derivations, code and runs; Haoyu Sun directed the work.
