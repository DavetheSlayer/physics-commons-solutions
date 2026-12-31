# PC-3589: plan for large-scale runs on Bridges-2 (PSC)

Bridges-2 is in maintenance until about January 2027 and SSH currently fails, so none of this has run yet. Everything below follows from what the 24-site results show (README.md §3): on clusters that fit the 12-site diamond-VBS cell, the J2<0 ground state can sit at an M point. So the large runs must resolve **all momenta**, not only Γ.

## A. 36-site 36d torus, exact diagonalization (the decisive cluster)
- Cluster: T1=(6,0), T2=(2,2) in units of (a1,a2). min L = 3.46. Point group C6v. It contains Γ, all three M points and both K points, and it fits the 12-site VBS cell.
- Hilbert space: Sz=0 has C(36,18) = 9,075,135,300 states. The symmetry group (12 translations × 12 point operations × spin flip) has 288 elements, so a Γ 1D-irrep sector has about 3.15e7 states. An M sector (little group D2, 96 elements) has about 9.5e7, and a K sector (C3v, 72 elements) about 1.3e8.
- Code changes needed in ked.c:
  1. 64-bit states (N=36 > 32) with 5-byte permutation tables.
  2. The rep map: a sector has more than 2^24 representatives, so store a uint32 index plus a uint16 operation. That is 6 B × 9.08e9 = 54 GB, which fits an RM-512 node (512 GB). The alternative is on-the-fly representative search with 288 operations per lookup, which needs no table but runs about 20× slower.
  3. Build the basis in parallel with OpenMP (two passes with a prefix sum).
  4. Keep the existing two-pass Lanczos (6 vectors: 1.5 GB at Γ, 4.5 GB at M).
- Cost estimate (RM-512 node, 128 cores): one matvec at Γ is about 3.15e7 × 72 off-diagonal lookups ≈ 2.3e9 random reads, roughly 10 s. One eigenpair takes about 250 matvecs, or about 45 min. M sectors take about 3× longer, K about 4×.
- Runs:
  - J2 ∈ {−0.08, −0.065, −0.05, −0.04, −0.03, −0.02, −0.01, 0, +0.01, +0.02, +0.05} at J3h=0, plus 6 points on the path (−0.04,0) → (−0.4,−0.8) into the Wietek–Läuchli VBS.
  - Sectors: the four Γ 1D irreps (two states each), M.D2 irreps A1 and A2 (two each), and the K-point triplet (Sz=1, one state).
  - Total about 250–300 node-hours.
- Measurements:
  - The global ground state's quantum numbers versus J2.
  - Overlaps and fidelity of the lowest state in each sector.
  - The Γ–M singlet gap compared with the 24-site result.
  - Connected dimer–dimer correlations and the diamond-VBS order parameter of Wietek–Läuchli Eq. 7, computed on the fly from the rep table: about 1–2 node-hours per state.
  - The bond pattern of the Γ⊕M symmetry-broken combinations, as in our broken.py.
- Decision rule: if 36d shows a Γ↔M (or Γ↔Γ-irrep) ground-state crossing for J2 < 0, and the M singlets become degenerate with Γ (a VBS tower), that is strong evidence for a phase transition into a symmetry-broken state. If the ground state stays at Γ.A1 with a finite singlet gap and a small fidelity peak, that favours continuity.

## B. Cylinder DMRG (two-dimensional limit along one direction)
- Code: block2 or ITensor with SU(2) symmetry.
- Geometries: YC8 and YC12 kagome cylinders (circumference 4 and 6 unit cells; YC12 contains the M points and fits the 12-site VBS cell), with lengths L_x = 2 × circumference, in both topological sectors (even and odd boundary).
- Bond dimension: up to 6,000 SU(2) multiplets on YC8 (about 40 GB) and 10,000–12,000 on YC12 (about 150–250 GB, RM-512 or EM).
- J2 grid: {−0.07, −0.05, −0.03, −0.02, −0.01, 0, +0.02} at J3h=0, plus the VBS reference point (−0.4,−0.8).
- Measurements: energy and its J2 derivatives (from Hellmann–Feynman ⟨H2⟩), dimer–dimer correlations and the bond-texture pattern in the bulk, entanglement entropy and spectrum, spin and dimer correlation lengths, and, from excited-state DMRG, the singlet gap at the M momentum.
- Cost: about 24 node-hours per point on YC8 (7–8 points ≈ 200 node-hours) and about 60–100 node-hours per point on YC12 (5 points ≈ 400 node-hours).

## C. Order and budget
1. Port ked.c to 64 bits and validate on 27- and 30-site tori on one RM node (about 10 node-hours).
2. 36d Γ and M scans (about 250 node-hours).
3. YC8 DMRG scan.
4. YC12 DMRG at the points the 36d data flags.

Total about 900–1,000 RM node-hours (about 115k–130k core-hours).
