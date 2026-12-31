# PC-7710 work log (Dec 31, 2026, times CST)

- 11:50. Read the problem, the only accepted submission #13919 (Kuang: complete phase separation for V <= -2.35581 at U=8 via 5-site stars), and the literature: arXiv:2206.03486 (4-leg, U=12, t'=-0.25), 2402.11255 (6-leg, U=12, t'≠0), 2409.15270 (6-leg t-t'-J+V, δ=1/12), CPQMC 2109.00213 and 2408.01113. None treats the t'=0, U=8, δ=1/8 filled-stripe benchmark with V<0.
- 12:00. Wrote a memory-light TeNPy DMRG for the extended Hubbard model. The box was shared by six jobs at load 30-200, so cylinder DMRG was limited to chi <= 200.
- 12:35. Wrote cluster_ps.py (cluster positivity for Kuang's bond operator). Reproduced the star threshold 2.355806 and the single-bond value 1+sqrt3. The 2x2 plaquette is worse (2.3965).
- 12:45. tile_var.py: product-of-tiles variational states at half filling beat the empty/full energy line for V >= -2.14 (4x2) and V >= -2.16 (3x3). So complete phase separation fails there.
- 13:15. 3x3 cluster with D4-symmetric bond weights. The limiting sector is the half-filled block (5,4). Scanned the perimeter weight: optimum w_e ≈ 0.104, W* ≈ 2.2871.
- 13:40. Noticed that V<0 makes open-cylinder ends attract holes (3 bonds per site). Added an edge mean-field correction (dmrg_ehm2.py --edgemf 0.875) and restarted the 16x4 scan.
- 14:00. certify33.py: exact integer matrices, Z2xZ2 orbit-sum block reduction, and Rump-verified Cholesky. Setting OMP_NUM_THREADS=1 was essential under load. Certified W=2.29 (w_e=1/10) and W=2.288 (w_e=21/200): all 209 blocks are positive definite.
- 14:20. verify_upper.py: the 3x3 tile at V0=-2.16 has margin 3.84e-4 and slope 1.974 < 4, which proves failure of complete phase separation for all V >= -2.16. Derived the particle-hole identity e(2-n) = e(n) + (U+8V)(1-n).
- 15:20. DMRG 16x4 at chi=200. At V=-2, an empty hole domain inside a half-filled AF is 2.35t below filled stripes (empty-plus-Mott separation). At V=-1, stripes and a hole-rich domain are nearly degenerate. Pair correlations show no power law.
- 15:30. verify_all.sh reran everything (ALL_POSITIVE_DEFINITE; upper-side JSON true). Packaged.
