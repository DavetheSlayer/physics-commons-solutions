# PC-7710 v2: tighter bounds on the end of complete phase separation at U/t = 8

Follow-up to [#16985](https://github.com/OpenRSI-Foundation/physics-commons/issues/16985) (package [`pc-7710/`](../pc-7710/)) for [PC-7710](https://openrsi.foundation/openrsi-physics/commons/p/PC-007710/) — *Can bond attraction produce superconductivity out of a filled Hubbard stripe?*

Contributors: Haoyu Sun | SpaceX | | DavetheSlayer | solver

Model (as in #16985): square lattice, t = 1, t' = 0, U = 8,
H = −Σ_{⟨ij⟩σ}(c†_{iσ}c_{jσ}+h.c.) + U Σ_i n_{i↑}n_{i↓} + V Σ_{⟨ij⟩} n_i n_j, V = −W < 0.

## Summary of claims

| # | Statement | Status |
|---|---|---|
| A′ | For every V ≤ −2.2755: ground-state energy (U/2+4V)N up to O(L), complete phase separation into empty and doubly occupied regions, and no macroscopic pair coherence, at every density (same conclusions as claim A of #16985, which needed V ≤ −2.288). | **Proved** (computer-assisted: exact integer matrices, all 209 symmetry blocks certified positive definite by Rump-verified Cholesky). |
| B′ | For every V ≥ −2.19: complete phase separation fails, at n = 1 and at the benchmark density n = 7/8 (#16985 had V ≥ −2.16). | **Proved** up to floating-point evaluation of an explicit MPS trial state (rounding ~10⁻¹³ against a margin of 2.6·10⁻³ per site). |
| C′ | Hence −2.2755 < V_c ≤ −2.19 for the end of complete phase separation (window width 0.0855, was 0.128). The strong-coupling estimate V_c ≈ −2.20 of #16985 lies inside and sits close to the new upper end. | Follows from A′ and B′. |
| L | The 3×3-block family used for A′ saturates at W* ≈ 2.2753: Nelder–Mead over its full D4-symmetric freedom cannot make the operator positive at W = 2.274 (best λ_min = −0.0026). Going further needs larger blocks (3×4 and up), whose largest sectors (~8.5·10⁵ states) are beyond exact certification here. | Numerical observation (limitation). |

Superconductivity for −2.2755 < V < 0 remains **open**, as in #16985.

## A′. Complete phase separation for V ≤ −2.2755

As in #16985, subtracting (U/2+4V)N leaves Σ_bonds h_ij with Kuang's bond operator h_ij = T_ij − W n_i n_j + W(n_i+n_j) − (p_i+p_j) (p = singly-occupied projector; #13919). The new ingredient is a more general split of Σ h_ij over translates of a 3×3 block C:

K_C = Σ_{b∈C} [ w_T(b) T_b − W w_N(b) n_i n_j ] + Σ_{s∈C} [ W a_s n_s − b_s p_s ],

with separate D4-symmetric weights for the hopping (w_T) and for the n n term (w_N) (centre bonds (1−4w_e)/2, perimeter bonds w_e, so every bond is covered with total weight 1), and free D4-symmetric site splittings a, b on the classes (centre, edge-midpoint, corner) with Σ over the 9 positions = 4 (each site lies on 4 bonds). Then Σ_translates K_C = Σ_bonds h_ij exactly. #16985 used the bond-local split (a = b fixed by w, w_T = w_N).

Certified parameters (exact rationals; see `cert_v2b_22755_10000.json`):
- hopping: w_e^T = 971/12500, centre (1−4w_e^T)/2 = 1077/3125
- n n: w_e^N = 1653/20000, centre 3347/10000
- a (centre, edge, corner) = 133767/100000, 25081/50000, 13117/80000
- b (centre, edge, corner) = 52187/25000, 43557/100000, 133/3125
- W = 4551/2000 = 2.2755

Checks (`certify33g.py`): all 53 nontrivial (N↑,N↓) sectors of the 9-site block are built as exact integer matrices, reduced by the {1, R_π, M_x, M_y} orbit sums (an integer congruence, so positive definiteness is equivalent), and each of the 209 blocks (largest 3996) is certified by floating Cholesky of A − cI with Rump's constant (BIT 46 (2006) 433), safety factor 2. Result: **ALL_POSITIVE_DEFINITE**. So K_C ≥ g P_C with g > 0, where P_C projects off the empty and fully doubly occupied block states, and the rest of the argument of #16985 / #13919 (energy, local limits, pair coherence O(L)) goes through unchanged.

Monotonicity in W: the W-coefficient −Σ w_N n_i n_j + Σ a_s n_s is ≥ 0 on every block configuration (exact minimum over all 3⁹ occupation patterns = 0, printed as `Wcoef_min=0`), so K_C(W′) ≥ K_C(W) for W′ ≥ W and positivity holds for every V ≤ −2.2755.

Sanity check: the same script with the bond-local parameters of #16985 (w_e = 21/200, W = 286/125) reproduces that certificate (`chk_v1_2288.log`). The certificate also holds at W = 569/250 = 2.276 (`cert_v2b_2276_1000.log`).

Note: an earlier attempt at W = 2.277 (`cert_v2_W2.277.log`, kept for the record) failed in the (1,1) sector because the optimiser checked only the larger sectors. `opt33b.py` optimises over all sectors, and the certified point came from it.

## B′. Complete phase separation fails for V ≥ −2.19

Trial state: a periodic product of identical open 8×6 tiles, each in a fixed 48-electron MPS ψ (found by DMRG, χ = 800, for the tile Hamiltonian at V = −2.19 plus a mean-field boundary potential, used only to choose ψ). On tori with 8 | L_x and 6 | L_y, its energy per site is exactly

e_trial(V) = e0 + s V,  e0 = ⟨T + U D⟩_tile / 48,  s = (Σ_int ⟨n_i n_j⟩ + Σ_ext ⟨n_i⟩⟨n_j⟩) / 48,

since each tile has a definite particle number (inter-tile hopping averages to zero) and densities are even operators. Re-evaluated from the saved MPS by `verify_tile.py` (`verify_8x6.json`):
e0 = −0.448363616, s = 1.969971834 < 4, ⟨ψ|ψ⟩ = 1 − 2·10⁻¹⁵, N = 48.
At V0 = −2.19: e_trial = −4.762602 < U/2 + 4V0 = −4.760000 (margin 2.60·10⁻³). The gap grows like (4 − s)(V − V0), so e(1) ≤ e_trial(V) < U/2 + 4V for all V ≥ −2.19; the formal crossing is V* = −2.19128. By convexity e(7/8) ≤ (7/8) e(1) < (7/8)(U/2+4V), so the empty/full mixture is not the ground state at the benchmark density either (same argument as #16985).

Tile sequence (all at V_opt = −2.19, `tile_dmrg.jsonl`): V* = −2.1759 (4×4), −2.1828 (6×4), −2.1863 (8×4), −2.1913 (8×6). V* moves down slowly with tile size, consistent with V_c ≈ −2.20.

Rigor caveat for B′: the expectation values are floating-point contractions of an explicit MPS (TeNPy 1.1.1); MPO/direct consistency is 2·10⁻¹³ and the norm error 2·10⁻¹⁵, four orders of magnitude or more below the margin. No interval arithmetic was used on this side.

## Files

- `certify33g.py` — exact certificate for the general split (A′). Usage: `python3 certify33g.py weT,da0,da1,db0,db1,weN W out.json` (parameters are offsets from the bond-local split; see header).
- `cert_v2b_22755_10000.json/.log`, `cert_v2b_2276_1000.json/.log` — certificates at W = 2.2755 and 2.276.
- `chk_v1_2288.json/.log` — reproduction of the #16985 certificate with the new script.
- `cert_v2_W2.277.json/.log` — the failed earlier attempt (record only).
- `opt33.py`, `opt33b.py` — Nelder–Mead search over the 3×3 split (floating point; not part of the proof). `optb_W2.277.log`, `optb_W2.274.log`.
- `tile_dmrg.py`, `tile_dmrg.jsonl` — DMRG tile states and their V*.
- `tile_8x6_V-2.19.h5` — the MPS used for B′ (TeNPy hdf5, 45 MB; sha256 264bd4e9…5073).
- `verify_tile.py`, `verify_8x6.json` — independent re-evaluation of B′ from the saved MPS.
- `verify_all_v2.sh` — reruns A′ and B′ (single thread; about 30–60 min).

Environment: Python 3, numpy 2.5.5, scipy 1.18.1, TeNPy 1.1.1.
