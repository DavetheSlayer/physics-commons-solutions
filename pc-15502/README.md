# PC-15502: superexchange moves the intermediate spiral window toward the square lattice (finite-U exact diagonalization and DMRG, hole fraction 1/18-1/12)

Contributor: Haoyu Sun | SpaceX | | DavetheSlayer | solver

**Partial result. Numerical evidence only.** Nothing here is a theorem. All statements refer to the finite clusters and narrow cylinders listed below, and every number can be regenerated from the stored data with `./verify.sh`.

## Answer in one paragraph

We restore the superexchange of the large-U Hubbard model (the t-t'-J model with J = 4t²/U and J' = 4t'²/U) and track the intermediate-pitch spiral that the infinite-U studies find between the Nagaoka ferromagnet and the 120-degree state. On the 12-site torus at hole fraction 1/12, where we can scan finely, the spiral window **does not close at large finite U. It slides toward the square lattice.** Its centre follows t'_c(U) ≈ 0.297 − 3.31 J (J = 4t²/U; nine values of U from ∞ down to 50t, max residual 0.010t), and it keeps a width of roughly 0.03–0.05t. It reaches t' = 0 at J ≈ 0.090t (U ≈ 44.6t), and indeed no window with t' ≥ 0 is found for U = 45t, 40t or 30t. Two other geometries show the same displacement. On a width-2 cylinder, which allows any pitch, the ferromagnetic edge moves from above t' = 0.2 (U = ∞) to between 0.1 and 0.15 (U = 100t). The intermediate pitches at U = 100t are then at t' = 0.15 (0.272π) and 0.2 (0.478π), and for t' ≥ 0.3 the pitch matches the cylinder's own isotropic-triangle value. On the 18-site torus at hole fraction 1/18, U = 200t already moves the ferromagnet-to-120°-sector change to t' between 0.175 and 0.2. So at large but finite U a finite interval of intermediate t' still carries spiral correlations in every geometry we can converge, **but not where the infinite-U studies put it.** It is displaced toward the square lattice by an amount linear in J, and for hole fraction 1/12 it leaves the physical range t' ≥ 0 at U ≈ 45t. This is the many-body counterpart of the mean-field statement in #8950. We cannot settle whether a two-dimensional spiral survives in the thermodynamic limit.

## Setup (as in the problem)

Square lattice, hopping t on (1,0) and (0,1), t' on the (1,1) diagonal only (t'/t = 1 is the isotropic triangular lattice). Large-U Hubbard → t-t'-J model:
H = −Σ t_ij P(c†_iσ c_jσ + h.c.)P + Σ J_ij (S_i·S_j − n_i n_j/4), J_ij = 4t_ij²/U, with no double occupancy (the three-site terms of order t²/U are omitted; see Limitations). U = ∞ means J = 0.
Spiral family: q = (θ, θ). θ = 0 is the ferromagnet, θ = 2π/3 is the 120° state of the triangular lattice, and θ = π is Néel. Diagnostic: S(q) = N⁻¹ Σ_ij e^{iq·(r_i−r_j)} ⟨S_i·S_j⟩ (as in the problem), plus the total spin S of the ground state.

## Geometries and methods

1. **Exact diagonalization on two 2D tori** (`ed_torus.py`, matrix-free Lanczos, full SU(2) observables, averaged over the degenerate ground manifold):
   - 12 sites, L1 = (3,3), L2 = (2,−2), 1 hole (δ = 1/12). Allowed θ ∈ {0, π/3, 2π/3, π}.
   - 18 sites, L1 = (3,3), L2 = (3,−3), 1 hole (δ = 1/18). Allowed θ ∈ {0, π/3, 2π/3, π}.
   Both tori contain the ferromagnet, the 120° and the Néel wave vectors. (A 16-site torus with 2 holes was tried and discarded. At U = ∞ and t' = 0 it has an S = 0 ground state, the known small-cluster failure of Nagaoka ferromagnetism, so it cannot represent the infinite-U phase sequence.)
2. **DMRG on tilted cylinders** (`tjcyl.py`, TeNPy, U(1)×U(1) symmetric, χ up to 600–700). The circumference vector is W·(1,−1), so **every** pitch θ of the q = (θ,θ) family fits the circumference, and θ is read from the peak of S(θ,θ) over the central half of the cylinder.
   - W = 2: L = 12 (24 sites, 2 holes) and L = 24 (48 sites, 4 holes), δ = 1/12.
   - W = 3: L = 8 (24 sites, 2 holes). Only the infinite-U points that converged are used. Elsewhere the energy still moved by ≥ 10⁻² at χ = 700, so we do not use those points.

## Validation

- The DMRG Hamiltonian (lattice, Jordan-Wigner signs, exchange) agrees with an independent exact diagonalization (`ed.py`, no TeNPy) on a 12-site W = 4 cylinder with 2 holes, to 1e-8: E0 = −4.978855 (t' = 0.3, U = ∞) and −6.240450 (t' = 0.6, U = 20).
- The torus code in the half-filled (Heisenberg) limit peaks at (π,π) for t' = 0 and at (2π/3, 2π/3) for t' = 1.
- At U = ∞, all four geometries reproduce the published sequence ferromagnet → intermediate spiral → 120°-like (table A).
- **Calibration of the W = 2 cylinder:** at the isotropic triangle (t' = 1) the W = 2 pitch is 0.583π (U = ∞) and 0.628π (U = 100t), not 2π/3. W = 2 pitches are therefore compared with this value, not with 2π/3.

## Results

### A. Infinite U (reproduction)

| geometry | ferromagnet | intermediate | 120°-like |
|---|---|---|---|
| 12-site torus, δ=1/12 | t' ≤ 0.225 (S = 11/2) | 0.25 (S = 7/2, q = 0); 0.275–0.30 (S = 3/2, θ = π/3) | t' ≥ 0.325 (S = 1/2, θ = 2π/3) |
| 18-site torus, δ=1/18 | t' ≤ 0.25 (S = 17/2) | 0.30 (S = 5/2, θ = π/3) | t' ≥ 0.35 (S = 1/2, θ = 2π/3) |
| W=3 cylinder L=8, δ=1/12 | t' ≤ 0.25 | 0.30: θ = 0.41π (χ=700, ΔE 8e-4) | not converged |
| W=2 cylinder, δ=1/12 | t' ≤ 0.2 | 0.25: θ = 0.294π; 0.30: θ = 0.444π (L=12), 0.439π (L=24) | t' ≥ 0.5: θ = 0.57–0.59π (= W=2 value at t'=1) |

### B. The window moves with J (12-site torus, δ = 1/12, fine t' grid)

Intermediate window = the S = 3/2, θ = π/3 ground state (flanked by the ferromagnet / partly polarized S = 7/2 state on the left and the doubly degenerate S = 1/2, θ = 2π/3 sector connected to t' = 1 on the right).

| U/t | J/t | ferromagnet S=11/2 up to t' | S=3/2, θ=π/3 window | S=1/2 θ=2π/3 sector from t' | t' points |
|---|---|---|---|---|---|
| inf | 0.000 | 0.225 | 0.275–0.3 | 0.35 | 0–1 (17) |
| 1000 | 0.004 | 0.2 | 0.275–0.3 | 0.325 | 0–0.6 (15) |
| 400 | 0.010 | 0.2 | 0.25–0.275 | 0.3 | 0–0.6 (15) |
| 200 | 0.020 | 0.15 | 0.225–0.25 | 0.275 | 0–0.6 (15) |
| 150 | 0.027 | 0.14 | 0.2–0.22 | 0.24 | 0.02–0.26 (13) |
| 100 | 0.040 | 0.1 | 0.15–0.18 | 0.2 | 0–1 (28) |
| 70 | 0.057 | 0.06 | 0.1–0.12 | 0.14 | 0.02–0.26 (13) |
| 60 | 0.067 | 0.02 | 0.06–0.1 | 0.12 | 0.02–0.26 (13) |
| 50 | 0.080 | none | 0.01–0.04 | 0.1 | 0–1 (22) |
| 45 | 0.089 | none | none | — | 0–0.06 (7) |
| 40 | 0.100 | none | none | 0.04 | 0–0.06 (7) |
| 30 | 0.133 | none | none | 0 | 0–0.06 (7) |
| 20 | 0.200 | none | none | 0 | 0–1 (10) |

Linear fit of the window centre: **t'_c = 0.297 − 3.31 J** (J = 4t²/U), max residual 0.010. Extrapolated exit at t' = 0: J = 0.090, U = 44.6t, consistent with the direct scans at U = 45, 40, 30 (no window for t' ≥ 0).

### C. Width-2 cylinder, δ = 1/12 (pitch θ/π at the largest χ)

| U/t \ t'/t | 0 | 0.05 | 0.1 | 0.15 | 0.2 | 0.25 | 0.3 | 0.35 | 0.4 | 0.5 | 0.6 | 0.8 | 1 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| inf |  |  |  |  | 0.000 | 0.294 | 0.444 | 0.511 | 0.556 | 0.589 | 0.572 | 0.578 | 0.583 |
| 200 |  |  |  |  | 0.283 | 0.461 | 0.550 | 0.578 | 0.589 |  |  |  |  |
| 100 | 0.000 |  | 0.000 | 0.272 | 0.478 | 0.567 | 0.583 | 0.594 | 0.600 | 0.611 | 0.622 | 0.628 | 0.628 |
| 50 | 0.000 | 0.700 | 0.694 |  | 0.633 | 0.628 | 0.628 |  | 0.622 | 0.633 | 0.639 |  | 0.639 |
| 20 | 1.000 |  |  |  | 0.844 |  |  |  | 0.733 |  |  |  |  |

0.000 = ferromagnet (S(q) peaked at q = 0, fully polarized), 1.000 = Néel. χ = 600, |ΔE| ≤ 3.5e-3 between χ = 400 and 600, θ unchanged between χ stages to within 0.011π. Reference 120°-like values on this cylinder (t' = 1): 0.583 (U = ∞), 0.628 (U = 100t), 0.639 (U = 50t).

### D. 18-site torus, δ = 1/18

| U/t | t'/t | S | θ/π | GS degeneracy |
|---|---|---|---|---|
| inf | 0.2 | 17/2 | 0.000 | 1 |
| inf | 0.25 | 17/2 | 0.000 | 1 |
| inf | 0.3 | 5/2 | 0.333 | 1 |
| inf | 0.35 | 1/2 | 0.667 | 1 |
| inf | 0.4 | 1/2 | 0.667 | 1 |
| 1000 | 0.25 | 13/2 | 0.000 | 1 |
| 1000 | 0.3 | 3/2 | 0.333 | 1 |
| 400 | 0.2 | 17/2 | 0.000 | 1 |
| 400 | 0.25 | 5/2 | 0.333 | 1 |
| 200 | 0.1 | 17/2 | 0.000 | 1 |
| 200 | 0.15 | 17/2 | 0.000 | 1 |
| 200 | 0.175 | 17/2 | 0.000 | 1 |
| 200 | 0.2 | 1/2 | 0.667 | 1 |
| 200 | 0.25 | 1/2 | 0.667 | 2 |
| 200 | 0.3 | 1/2 | 0.667 | 2 |
| 100 | 0 | 17/2 | 0.000 | 1 |
| 100 | 0.05 | 17/2 | 0.000 | 1 |
| 100 | 0.1 | 1/2 | 0.667 | 2 |
| 100 | 0.15 | 1/2 | 0.667 | 2 |
| 100 | 0.2 | 1/2 | 0.667 | 2 |
| 100 | 0.25 | 1/2 | 0.667 | 2 |
| 100 | 0.3 | 1/2 | 0.667 | 2 |

Full tables, with energies, χ, energy changes and truncation errors: `results_tables.txt` (regenerate with `python3 make_tables.py`).

## Claims and their status

1. (Evidence, all four geometries) At U = ∞ and δ = 1/18–1/12, an intermediate-pitch regime sits between the ferromagnet and the 120°-like state near t' ≈ 0.25–0.35. This reproduces the infinite-U studies, on independent geometries.
2. (Evidence, 12-site torus, fine grid) With superexchange restored, the intermediate window persists for U ≥ 50t at δ = 1/12 but moves to smaller t' as t'_c ≈ 0.30 − 3.3 J, and it is absent for t' ≥ 0 at U ≤ 45t.
3. (Evidence, W = 2 cylinder) The same displacement appears with a continuously adjustable pitch: at U = 100t the ferromagnet extends only to t' between 0.1 and 0.15, intermediate pitches 0.272π and 0.478π appear at t' = 0.15 and 0.2, and t' ≥ 0.3 is 120°-like (within 0.05π of the cylinder's t' = 1 value). At U = 50t, t' = 0.2 is already 120°-like, and at t' = 0.05–0.1 the pitch (0.69–0.70π) lies beyond the 120°-like value toward Néel, matching the non-degenerate S = 1/2 state seen on the 12-site torus at U = 40–50t.
4. (Evidence, 18-site torus) At δ = 1/18 the window moves faster: at U = 200t the ferromagnet ends between t' = 0.175 and 0.2, and t' = 0.2–0.3 is S = 1/2 with θ = 2π/3. The S = 5/2, θ = π/3 point moves from t' = 0.3 (U = ∞) to t' = 0.25 (U = 400t); at U = 100t the ferromagnet ends between t' = 0.05 and 0.1. This fits a shift controlled by J/δ, but we have only two densities.
5. (Interpretation, not proven) Superexchange is a second frustration source that favours antiferromagnetic alignment on all bonds. It therefore relieves the kinetic frustration that destabilizes Nagaoka order at smaller t', so the instability, and the spiral that follows it, occur at smaller t'.

## Limitations

- Small 2D clusters (12, 18 sites, one hole) and quasi-one-dimensional cylinders (W = 2; W = 3 only at U = ∞). Torus momentum grids are coarse (θ in steps of π/3), so a pitch between π/3 and 2π/3 cannot be resolved on the tori. The W = 2 cylinder resolves θ but is quasi-1D. Its 120°-like pitch is 0.58–0.63π, not 2π/3.
- The quantitative coefficient 3.31 is for the 12-site torus at δ = 1/12. Its size dependence is unknown.
- The three-site (correlated hopping) terms of order t²/U are omitted. At U ≥ 50t they are of the same order as J, so for a quantitative comparison with the Hubbard model at U ~ 50t they should be included. The qualitative effect of J that we report may change.
- W = 3 cylinders could not be converged at finite U within our memory budget (≈450 MB per process). The suggested 18×6 Hubbard cylinders are out of reach here.

## Reproduce

```
./verify.sh          # validation (ED vs DMRG, Heisenberg limits, one phase-diagram point), ~5 min
python3 make_tables.py > results_tables.txt   # all tables from data/ (stored output: results_tables.txt; verify output: verify.log)
```
Individual runs (from `code/`): `python3 ed_torus.py --L1 3,3 --L2 2,-2 --tp T --U U --nh 1` and `python3 tjcyl.py --L 12 --W 2 --tp T --U U --nh 2 --chis 200,400,600` (U = 0 means U = ∞).
