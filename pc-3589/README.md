# PC-3589: direct valence-bond-solid test and connectivity map for the kagome J1–J2 model at weak ferromagnetic J2 (partial result)

**Problem:** [PC-3589](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3589). For the spin-1/2 kagome Heisenberg model with J1 = 1 and −0.065 ≲ J2 < 0, what is the two-dimensional ground state? Is it continuous with the J2 ≥ 0 spin liquid?

**Claim type:** partial result. We do **not** settle the two-dimensional limit.

**Contributors:** Haoyu Sun | SpaceX | | DavetheSlayer | solver

## 1. Results

Every number below comes from symmetry-resolved Lanczos exact diagonalization on periodic kagome tori (code in this folder). Residuals are below 1e-7 and states are classified by measured total spin. "Verified" means exact (graph isomorphism or matching ED energies to 1e-9). Everything else is finite-cluster numerical evidence.

### R1. Direct VBS test on clusters that fit the 12-site diamond-VBS cell (12 and 24-I): the J2<0 state is anti-correlated with the VBS texture
The reference is the Wietek–Läuchli VBS point (J2, J3h) = (−0.4, −0.8), with J3h across hexagons [PRB 102, 020411 (2020)]. We computed connected dimer–dimer correlations D_kl = ⟨(S_k·S_l)(S_0·S_1)⟩ − ⟨S_k·S_l⟩⟨S_0·S_1⟩ for all 41 nearest-neighbour bonds that don't touch the reference bond, in the Γ ground state of the 24-I torus [T = (2,0),(0,4)]:

| state (J2, J3h) | cos(D, D_ref) | O_ref = (1/N) Σ sign(D_ref) D |
|---|---|---|
| (−0.08, 0) | −0.276 | −0.0144 |
| (−0.05, 0) | −0.276 | −0.0138 |
| (−0.02, 0) | −0.275 | −0.0131 |
| (0, 0) | −0.273 | −0.0126 |
| (+0.02, 0) | +0.529 | +0.0353 |
| (+0.04, 0) | +0.522 | +0.0353 |
| (−0.112, −0.16) | −0.241 | −0.0097 |
| (−0.184, −0.32) | +0.580 | +0.0197 |
| (−0.22, −0.40) | +0.939 | +0.0440 |
| (0, −0.073) | +0.612 | +0.0422 |
| (−0.12, −0.291) | +0.824 | +0.0539 |
| (−0.40, −0.80) (reference) | +1 | +0.0392 |

Across −0.08 ≤ J2 ≤ 0, the Γ ground state has a single dimer texture: pairwise cosines are 1.00 to two decimals. That texture is **anti-correlated** with the texture at the VBS point. The J2 > 0 spin-liquid texture is positively correlated with it.

### R2. Connectivity: the J2>0 state, not the J2<0 state, connects smoothly to the VBS-point state
On 24-I, we followed the Γ ground state along two straight paths, with the overlap |⟨ψ_i|ψ_{i+1}⟩| between neighbouring points:
- Path from (+0.04, 0) to (−0.4, −0.8), 12 points: all step overlaps are at least 0.989, and the Γ gap stays at least 0.14.
- Path from (−0.04, 0) to (−0.4, −0.8), 11 points: a near-crossing at (−0.184, −0.32). The step overlap there is 0.85, the Γ gap shrinks to 0.037, and an M-point singlet crosses below the Γ ground state.
- |⟨GS(+0.04, 0) | GS(−0.04, −0.145)⟩| = 0.963, but |⟨GS(−0.04, 0) | GS(−0.04, −0.145)⟩| = 0.071. So a small ferromagnetic J3h at fixed J2 = −0.04 brings back the J2 > 0-type state.
- 12 sites: the same structure. Along (−0.04, 0) → VBS point there is an exact level crossing (different C6v irreps) between (−0.112, −0.16) and (−0.148, −0.24). The (+0.04, 0) path is smooth (step overlaps ≥ 0.9995). At fixed J2 = −0.04 the J2 < 0 B-type ground state gives way to the A1 state between J3h = −0.08 and −0.10.
- 24-I at fixed J2 = −0.04, varying J3h: same-irrep avoided crossing near J3h ≈ −0.08, where the two lowest fully symmetric singlets are 0.0058 apart. Overlaps with GS(−0.04, 0) are 0.861 and 0.479 at J3h = −0.08 and fall to 0.104 / 0.079 at J3h = −0.10 / −0.12, where the ground state matches GS(−0.04, −0.145) (overlaps 0.989 / 0.997). Lowest-singlet gaps: 0.0705 (J3h = −0.02) → 0.0058 (−0.08) → 0.047 (−0.10) → 0.098 (−0.12).

**Interpretation (evidence, not proof):** on the clusters that fit the VBS cell, the weak-ferromagnetic-J2 ground state is neither a precursor of the diamond VBS nor smoothly connected to the J2 > 0 state. It is a separate finite-size state, confined to a narrow pocket next to the J3h = 0 axis.

### R3. Limitation, made quantitative: 12 and 24-I cannot host the diamond VBS, so they cannot prove or rule out a VBS phase
The reviewer suggested 12, 24-I and 36 sites. At the Wietek–Läuchli VBS point, the VBS tower (Γ plus three quasi-degenerate M-point singlets, as on 36d) is absent on both small clusters:
- 24-I: lowest M-point singlets at 0.285 (M1, M3) and 0.313 (M2) above the ground state; the Γ gap is 0.26.
- 12: M singlets at 0.365.

Along J3h = 0 for −0.10 ≤ J2 ≤ +0.01, the M1 and M3 singlets on 24-I stay at 0.21–0.39. R1 and R2 therefore test **whether the J2 < 0 state resembles the VBS**, and it doesn't. Whether the two-dimensional J2 < 0 ground state orders needs 36d or larger (see BRIDGES2_PLAN.md).

### R4. Verified: ground-state momentum on width-2 tori depends on the boundary twist
The nearest-neighbour bond graphs of 24-I [(2,0),(0,4)] and 24-II [(2,0),(1,4)] are isomorphic. The coloured J1+J2 graphs are not. This was checked with VF2 in iso24.py. So at J2 = 0 the spectra are identical with relabelled momenta: E(24-I, M2 = (0,1/2)) = E(24-II, Γ) = −10.759897248084 (agreement to 1e-13).

On 24-I the lowest state for −0.10 ≤ J2 ≤ +0.01 is at M2, 0.03–0.054 below the lowest Γ state. On 24-II the ground state is at Γ (J2 = −0.05, 0, +0.05). The "Γ-sector avoided crossing at J2 ≈ 0" on 24-I is therefore between excited states for J2 < 0.015. Ground-state quantum numbers on min-L = 2 tori are boundary artefacts and shouldn't be used to locate transitions.

### R5. Reproduction and cluster survey (lowest state in the k=0, C2-even, spin-flip-even sector)
| cluster | min L | gap minimum (J2) | lowest-state overlap J2=−0.05 vs +0.05 | notes |
|---|---|---|---|---|
| 12 [(2,0),(0,2)] | 2 | — | — | ground state changes C6v irrep between J2 = 0.02 and 0.03 (literature: 0.0262) |
| 24-I [(2,0),(0,4)] | 2 | 0.0197 (J2 = 0) | 0.005 (vs +0.02 and +0.04; +0.05 not run) | sharp same-irrep avoided crossing between 0 and +0.01 |
| 24-II [(2,0),(1,4)] | 2 | 0.0065 (−0.05) | 0.029 | lowest C2-even state changes irrep twice for J2 < 0 |
| 24-III [(4,0),(1,2)] | 2.646 | 0.0709 (+0.03) | 0.5363 | matches #12813 exactly; largest fidelity at +0.03…+0.05 |

24-III reproduces the numbers in submission #12813 (overlap 0.5363, Δmin = 0.0709), which independently cross-checks both codes. We did not finish the 27-site tori under the shared-machine load. The reviewer's 27-site (3,0),(1,3) value (≈0.08) is not re-derived here.

## 2. Method
- ked.c: Lanczos with a symmetry-adapted basis (translations, point-group 1D irreps, spin inversion) and an O(1) representative lookup table (Lin tables). Lanczos runs in two passes with deflation and restarts until the residual is below 1e-7. Total spin comes from ⟨S²⟩ over all pairs. Dimer correlations use on-the-fly full-basis amplitudes.
- geom.py: kagome tori, bonds (J1, J2, J3h across hexagons), point operations about a hexagon centre, momenta.
- Caveat: on min-L = 2 tori (12, 24-I) some J3h bonds are doubled under periodic folding. We keep the folded torus Hamiltonian.

## 3. Verification
`python3 verify.py` (quick mode, a few minutes on one core; needs python3 with numpy, scipy, networkx and gcc with OpenMP):
- Rebuilds the code.
- Checks the Lanczos energies against dense ED on 12 sites.
- Checks the 24-I/24-II graph isomorphism.
- Recomputes the 24-I M2 and 24-II Γ energies at J2 = 0, which must agree to 1e-8.
- Prints the energy, spectroscopy and dimer-correlation tables from the stored outputs in `results/`.

The overlap tables need the eigenvectors (about 200 MB, not stored here), so quick mode prints their stored output (`stored_overlaps.txt`). `python3 verify.py --full` reruns every scan and recomputes the overlaps (several CPU-hours). `verify_output.txt` is the output of a run that had the eigenvectors present.

## Files
- **ED code:** `ked.c`.
- **Lattice geometry:** `geom.py`.
- **Drivers:** `edlib.py`.
- **Scans:**
  - `stage1.py`: Γ sectors.
  - `stage1k.py`: momentum survey.
  - `stage2.py` and `stage2m.py`: 24-I Γ and M scans along the line and paths.
  - `run_G.py` and `run_pt.py`: extra scans and single points.
  - `stage3.py`: dimer correlations.
  - `broken.py`: Γ⊕M bond pattern.
- **Analysis:** `analyze1.py`, `analyze2.py`, `analyzeG.py`, `analyzeM.py`, `analyze3.py`, `xover.py`, `j3ov.py`, `iso24.py`.
- **Stored outputs:** `results/`, as scan `.dat` files, configs, `dimer_corr.json` and momentum-survey outputs.
- **Bridges-2 plan:** `BRIDGES2_PLAN.md`, the costed plan for the 36-site ED and cylinder DMRG.

## 4. What is open
- The two-dimensional ground state for −0.065 ≲ J2 < 0. The next decisive step is the 36d torus (all momenta, including M, and the VBS order parameter) plus YC8/YC12 DMRG; costed in BRIDGES2_PLAN.md (about 900–1,000 Bridges-2 RM node-hours).
- 27-site tori and the reviewer's 27-site (3,0),(1,3) overlap; chirality and nematic tests.
