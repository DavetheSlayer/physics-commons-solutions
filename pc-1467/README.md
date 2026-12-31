# PC-1467 — Projected chiral kagome trial states vs the projected Dirac spin liquid (partial result)

Contributor: Haoyu Sun | SpaceX | | DavetheSlayer | solver

## Result (short)
For the spin-1/2 nearest-neighbour kagome Heisenberg antiferromagnet (J=1, energies per site):

1. **Projected Messio–Bernu–Lhuillier (MBL) chiral Z2 Schwinger-boson spin liquid (cuboc1 ansatz)**: first Gutzwiller-projected variational energies beyond 12 sites. Within a 3-parameter family that contains the MBL self-consistent point, the best projected energies are
   - N=12 (exact enumeration): −0.43724 (MBL S=1/2 point: −0.43567); Dirac −0.43066; ED −0.45374
   - N=24 (VMC): −0.4275(7); Dirac −0.4399(4)
   - N=36 (VMC): −0.4186(10); Dirac −0.4299(3)
   - N=48 (VMC, 2 chains, limited statistics): −0.4160(40) (best chain; other parameter point −0.4077(31)); Dirac −0.4286 … −0.4295 (three boundary conditions)
   It beats the Dirac state only on the 12-site torus. On every cluster with N ≥ 24 it lies above Dirac by a roughly constant margin ΔE = E_MBL − E_Dirac = +0.0124(8) (N=24), +0.0113(10) (N=36), +0.013(4) (N=48), with no trend towards closing. **Answer for (i): no — the projected MBL state does not reach a lower energy than the projected Dirac state on any cluster of 24 sites or more, including 48.**
   Projection preserves time-reversal breaking: on 12 sites, the exact projected state has scalar chirality 0 on triangles but ±0.138 on three consecutive hexagon sites and ±0.0736 on second-neighbour hexagon triangles.
2. **Projected chiral (pinwheel) hexagonal VBC (Poilblanc–Misguich 2011)**: built as a Gutzwiller-projected fermionic state on the Dirac [0,π] sign structure with the 36-site HVBC pattern. The pattern is obtained by exhaustive enumeration of all 8192 dimer coverings of the 36-site torus: 2 perfect (resonating) hexagons + 1 pinwheel of fixed handedness per cell. Bond modulations δ_H (hexagon edges), δ_P (pinwheel dimers), δ_D (other dimers) and an optional T-breaking flux θ through the six pinwheel triangles were scanned on N=108. Every modulation ≥0.25 and every θ ≥ 0.2 raises the energy above Dirac. Near δ=0 the Dirac state is stationary (by symmetry the first-order change vanishes), and correlated sampling (3000 configurations from |ψ_Dirac|², reweighted; jackknife errors) gives only positive shifts E(δ)−E_Dirac:
   (δ_H,δ_P,δ_D,θ) = (0.05,0,0,0): +0.000030(33); (0.1,0,0,0): +0.000099(61); (0,0.1,0,0): +0.000147(87); (0,0,0.1,0): +0.000259(94); (0.05,0.05,0.05,0): +0.000175(70); (0.1,0.1,0.1,0): +0.000535(160); (0,0,0,0.1): +0.000068(12).
   Direct VMC on N=108 (4000 samples each; Dirac −0.42849(17)): δ_H=δ_P=δ_D=0.25: −0.42749(19); 0.5: −0.42229(23); 1.0 single-class: −0.4198 … −0.4240; θ=0.2/0.5/1.0 at δ=0: −0.42682(20) at 0.5, −0.42303(17) at 1.0. **Answer for (ii) within this construction: no.**

## Not claimed
- Not a proof; all large-N numbers are variational Monte Carlo estimates with statistical errors.
- MBL's footnote that the projected 12-site energy is "exact up to 3 digits" was not reproduced (we get 0.016–0.018 above ED for every parameter tried).
- The 48-site Schwinger-boson numbers have limited statistics (each amplitude is a 24×24 complex permanent). Parameters were optimised on 24/36 sites, not 48. Clusters with more than 48 sites are out of reach for permanent-based amplitudes (2^{N/2} cost), so the "≥48 with extrapolation" requirement is met only at N=48 for state (i). The roughly constant positive gap over N=24–48 makes a crossing at larger N implausible, but this is evidence, not a controlled extrapolation.
- For (ii), we realise "chiral VBC" as a projected fermionic state with uniform pinwheel handedness (spatial chirality), plus a T-breaking flux variant. A projected nearest-neighbour RVB with QDM amplitudes was not constructed.

## Method
- Lattice: kagome tori with superlattice vectors T1,T2 (cell units): 12 (2,0),(0,2); 24 (2,0),(0,4); 36 (2,2),(−2,4); 48 (4,0),(0,4); 108 6×6; 144 (4,4),(−4,8); 192 8×8.
- SBMFT (ksbmft.py): k-space mean field with A and B bond fields on the 12-site cuboc1 cell, seeded from the classical cuboc1 spinors (found by backtracking: triangles sum to zero, hexagon-opposite spins antiparallel). Reproduces MBL Table 1 at S=1/2: E_MF=−0.47173 (MBL −0.4717), |A|=0.51664 (0.51660), |B|=0.17622 (0.17616).
- Projection: the Bogoliubov vacuum is exp(Σ F_ij b†_i↑ b†_j↓)|0⟩, F=(X†)^{-1}Y†, with F antisymmetric (singlet; checked to 1e-15). Projected amplitude ψ(σ)=perm F[up sites, down sites]. Permanents use Glynn's formula with Gray code (8-lane SIMD; checked against brute force; 48-site configurations agree to ~1e-10 relative between row orderings).
- Variational family for (i): SBMFT fields at S∈{0.366, 0.5}, B rescaled by b∈{0,0.5,1,1.5}, λ = l·λ_min(cluster) with l∈{1.001…1.3}.
- Dirac and VBC: Slater-determinant VMC (fvmc.py) with Sherman–Morrison updates; off-diagonal sign convention checked against exact projection at N=12. Boundary twists are periodic or antiperiodic, closed shell only.

## Files
Data: data/scan (36/24-site SB scans: summary_N*.txt, raw per-sample energies *.out), data/run48 (48-site chains a,b: one E/site per line; first 10 discarded as burn-in), data/dirac (Dirac VMC samples per cluster/twist), data/vbc (N=108 HVBC scan log, reweighting log and raw npz). verify.log = output of verify.py.

Code: kag.py, ksbmft.py, sb_setup.py, mkin.py, vmc_perm.c (VMC/exact for permanent states), fvmc.py, run_dirac.py, hvbc.py, vbc.py, scan_vbc.py, reweight_vbc.py, ed.py, chirality12.py, verify.py, scan/, run48/, logs.

## Reproduce
gcc -O3 -march=native -o vmc_perm vmc_perm.c -lm ; python3 verify.py   (checks [1]–[4], a few minutes)
