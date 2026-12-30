# PC-4354 Block H15 Work Log
# Started: 2026-12-24 16:08 CST (UTC-6)
# Target: Physics Commons PC-4354, Block H15 ("With diagonal hopping t' = -0.2", U = 8, doping 1/8, Data and expert review)

## 2026-12-24 16:08 CST — Literature & Convention Verification
- Verified PC-4354 hubbard-2d definitions from https://openrsi.foundation/openrsi-physics/hubbard-2d/:
  - H = -t sum_{<i,j>,s} (c^dag_{i,s} c_{j,s} + h.c.) - t' sum_{<<i,j>>,s} (c^dag_{i,s} c_{j,s} + h.c.) + U sum_i n_{i,up} n_{i,dn}
  - Parameters: t = 1, t' = -0.2 (so diagonal hopping coefficient is -t' = +0.2), U = 8, density n = 7/8 (1/8 hole doping, N_up = N_dn = 7*Lx*Ly/16).
  - Site-centered singlet d-wave operator:
    Delta_x = (4*sqrt(2))^{-1} sum_{e in {+x,-x,+y,-y}} eta_e (c_{x,up} c_{x+e,dn} - c_{x,dn} c_{x+e,up}), eta_{+/-x} = +1, eta_{+/-y} = -1.
  - P_L = L^{-4} sum_{x,y} <Delta_x^dag Delta_y>; Q_L = average of Wick-subtracted <Delta_x^dag Delta_y>^{conn} over separations >= L/(2*sqrt(2)).
- Opened and checked abstracts of the Dec 2026 / recent preprints cited on hubbard-2d and issue #6085:
  - arXiv:2608.12465 (Rende, Viteritti, Georges): SBP NQS up to 24x24, claims robust d-wave SC at t'=-0.2, U=8, n=7/8.
  - arXiv:2612.27931 (Loehr, Clark): TC-NNBF with TABC tiled to larger lattices, finds spin stripes and NO long-range d-wave pairing.
  - arXiv:2611.16430 (Shang, Yang): MR-nVAFQMC up to 32x32, finds half-filled antiphase walls with strong local d-wave pairing at t'=-0.2, unresolved at >=1 stripe period (within uncertainties allowing weak SC).
  - arXiv:2610.30321 (Chen et al. 2026): Neural tensor network & backflow up to 32x32, extreme milli-t competition; H15 extrapolations range from 0.011(3) to 0.019(4).
  - arXiv:2511.18644 (Jiang, Devereaux, Kivelson): 8-leg DMRG cylinders at t'<=0, CDW with short-ranged SC correlations.
  - arXiv:2303.08376 (Xu et al. 2024, Science): AFQMC+DMRG, finds d-wave SC coexisting with partially filled stripes (filling 0.6-0.8) on hole-doped side.


## 2026-12-24 17:28 CST — Phase 2A Progress (Script Hardening, DQMC Finite-T Tori, 16x4 Cylinder Start)
- **Script fix (`scripts/dmrg_h15.py`)**:
  - Repaired truncated `main()` in `dmrg_h15.py` (which had been cut off at line 323).
  - Added atomic incremental JSON saving (`.tmp` + `os.replace`) after **every** `chi` step, optional `--save_mps` / `--resume_mps` checkpointing, and `max_trunc_err: None`, `norm_tol: 1e-3` so TeNPy does not abort on low-`chi` truncation consistency checks.
  - Running PID `3040767` (`torus_8x4`) was left untouched.
- **Julia DQMC finite-T periodic torus benchmark (`scripts/dqmc_h15_tori.jl` -> `results/dqmc_tori_U8_tp-0.2.json`)**:
  - Command: `JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --project=/workspace/hubbard-dqmc/env /workspace/pc4354-h15/scripts/dqmc_h15_tori.jl`
  - Verified exact Wick subtraction at `U=0` (`4x4, beta=2.0`): `|P_L_conn| = 1.19e-18`, `|Q_L| = 3.77e-19`.
  - `U=8, t'=-0.2, n=7/8, dtau=0.1` (10 jackknife bins, `N_therm=400`, `N_meas=2000-3000`):
    - `4x4, beta=2.0`: `<sgn>=0.9760+-0.0087`, `<n>=0.8737+-0.0010`, `E/N=-0.67924+-0.00612`, `P_L=9.629e-3+-1.83e-4`, `Q_L=-1.370e-4+-8.14e-5`, `S(pi,pi)=0.3495+-0.0082`
    - `4x4, beta=3.0`: `<sgn>=0.6373+-0.0187`, `<n>=0.8706+-0.0023`, `E/N=-0.73401+-0.00708`, `P_L=1.054e-2+-3.45e-4`, `Q_L=-2.897e-4+-1.63e-4`, `S(pi,pi)=0.4166+-0.0145`
    - `8x8, beta=2.0`: `<sgn>=0.9430+-0.0065`, `<n>=0.8783+-0.0009`, `E/N=-0.67540+-0.00307`, `P_L=2.225e-3+-2.27e-5`, `Q_L=-7.98e-7+-2.51e-6`, `S(pi,pi)=0.3230+-0.0036`
    - `8x8, beta=3.0`: `<sgn>=0.3287+-0.0249`, `<n>=0.8754+-0.0011`, `E/N=-0.71676+-0.00502`, `P_L=2.416e-3+-1.33e-4`, `Q_L=-6.19e-5+-1.75e-4`, `S(pi,pi)=0.3774+-0.0209`
- **16x4 cylinder DMRG (`results/cyl_16x4_U8_tp-0.2.json`, PID `3082794`, running)**:
  - Command: `OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 nohup python3 -u /workspace/pc4354-h15/scripts/dmrg_h15.py --Lx 16 --Ly 4 --bc_x open --bc_y periodic --U 8 --tp -0.2 --nup 28 --ndn 28 --chis 200,500,1000,1500 --max_sweeps 16 --ref_x 4,5 --out /workspace/pc4354-h15/results/cyl_16x4_U8_tp-0.2.json`
  - Saved `chi=200`: `E/N=-0.735560`, `trunc=1.54e-3`, `P_L=4.0740e-3`, `P_L_conn=1.1798e-3`, `rss=212MB`, `t=500.8s`.
  - Still sweeping `chi=500` (RSS ~406 MB, 23 min elapsed); `chi=1000, 1500` queued in same process.
- **8x4 torus DMRG (PID `3040767`, running)**:
  - Completed `chi=200` (`E/N=-0.733367`) and `chi=500` (`E/N=-0.746780`, `Q_L=+2.024e-4`); currently sweeping `chi=1000` (58 min elapsed, RSS ~1.16 GB).
- **Deferred to Phase 2B (due to 1.2 GiB available RAM cap on shared box while 2 DMRG jobs run)**:
  - Collect `torus_8x4_U8_tp-0.2.json` once PID `3040767` completes `chi=1000`.
  - Collect `cyl_16x4_U8_tp-0.2.json` through `chi=1500`.
  - Re-run `torus_4x4` (`chi=200,500,1000`) to save full JSON `torus_4x4_U8_tp-0.2.json`.
  - Run `cyl_24x4` (`chi=200,500,1000`), `cyl_32x4`, `torus_12x4`, and fit-window / extrapolation analysis.

## 2026-12-24 18:01 CST — DMRG Monitor Update
- `torus_8x4` chi=1000 [GEOMETRY COMPLETE]: E0=-24.151894, E/N=-0.754747, trunc=7.12e-4, P_L=7.3635e-3, P_L_conn=2.2743e-3, Q_L=2.9493e-4, rss=1568MB, t=3990.6s
- `cyl_16x4` chi=500: E0=-47.868254, E/N=-0.747941, trunc=6.25e-4, P_L=4.2873e-3, P_L_conn=1.3531e-3, Q_L=None, rss=501MB, t=2447.1s
- Launched `torus_4x4` (PID 3157830, avail RAM was 3123 MB)

## 2026-12-24 18:30 CST — DMRG Monitor Update
- `torus_4x4` chi=500: E0=-11.731661, E/N=-0.733229, trunc=2.35e-3, P_L=1.5351e-2, P_L_conn=5.9047e-3, Q_L=1.3766e-3, rss=402MB, t=201.0s
- `torus_4x4` chi=1000 [GEOMETRY COMPLETE]: E0=-12.005072, E/N=-0.750317, trunc=1.87e-3, P_L=1.3393e-2, P_L_conn=8.4813e-4, Q_L=-8.6603e-5, rss=1165MB, t=672.0s
- Launched `cyl_24x4` (PID 3196318, avail RAM was 3721 MB)

## 2026-12-24 18:56 CST — DMRG Monitor Update
- `cyl_16x4` chi=1000: E0=-47.994255, E/N=-0.749910, trunc=2.07e-4, P_L=4.3557e-3, P_L_conn=1.5597e-3, Q_L=None, rss=1529MB, t=5289.1s

## 2026-12-24 19:26 CST — DMRG Monitor Update
- ALERT: `cyl_16x4` exited unexpectedly before completing all chis (200,500,1000 done). Log tail: chi=200 E0=-47.07587044 E/N=-0.73556048 trunc=1.54e-03 P_L=4.074011e-03 Q_L=None rss=212MB t=500.8s | /home/box/.local/lib/python3.13/site-packages/tenpy/algorithms/mps_common.py:810: TenpyInconsistencyWarning: Maximum truncation error (``max_trunc_err``) exceeded. |   consistency_check( | chi=500 E0=-47.86825401 E/N=-0.74794147 trunc=6.25e-04 P_L=4.287251e-03 Q_L=None rss=501MB t=2447.1s | chi=1000 E0=-47.99425486 E/N=-0.74991023 trunc=2.07e-04 P_L=4.355673e-03 Q_L=None rss=1529MB t=5289.1s
- `cyl_24x4` chi=500: E0=-71.964780, E/N=-0.749633, trunc=6.26e-4, P_L=2.6749e-3, P_L_conn=8.6979e-4, Q_L=None, rss=612MB, t=3054.2s
- Launched `cyl_32x4` (PID 3263383, avail RAM was 2839 MB)

## 2026-12-24 21:00 CST — DMRG Monitor Update
- `cyl_32x4` chi=500: E0=-95.977880, E/N=-0.749827, trunc=6.84e-4, P_L=1.9106e-3, P_L_conn=6.7756e-4, Q_L=None, rss=719MB, t=4163.6s

## 2026-12-24 21:28 CST — DMRG Monitor Update
- `cyl_24x4` chi=1000: E0=-72.462482, E/N=-0.754818, trunc=3.03e-4, P_L=2.7516e-3, P_L_conn=9.3470e-4, Q_L=None, rss=1955MB, t=9434.2s
- ALERT: `cyl_24x4` exited unexpectedly before completing all chis (200,500,1000 done). Log tail:   consistency_check( | chi=500 E0=-71.96478036 E/N=-0.74963313 trunc=6.26e-04 P_L=2.674947e-03 Q_L=None rss=612MB t=3054.2s | /home/box/.local/lib/python3.13/site-packages/tenpy/algorithms/mps_common.py:810: TenpyInconsistencyWarning: Maximum truncation error (``max_trunc_err``) exceeded. |   consistency_check( | chi=1000 E0=-72.46248163 E/N=-0.75481752 trunc=3.03e-04 P_L=2.751599e-03 Q_L=None rss=1955MB t=9434.2s
- ALERT: `cyl_32x4` exited unexpectedly before completing all chis (200,500 done). Log tail: chi=200 E0=-93.69555889 E/N=-0.73199655 trunc=1.67e-03 P_L=1.818850e-03 Q_L=None rss=241MB t=959.4s | final DMRG state not in canonical form up to norm_tol=1.00e-03: norm_err=4.46e-03 | /home/box/.local/lib/python3.13/site-packages/tenpy/algorithms/mps_common.py:810: TenpyInconsistencyWarning: Maximum truncation error (``max_trunc_err``) exceeded. |   consistency_check( | chi=500 E0=-95.97788049 E/N=-0.74982719 trunc=6.84e-04 P_L=1.910626e-03 Q_L=None rss=719MB t=4163.6s
- Launched `torus_12x4` (PID 3428708, avail RAM was 4480 MB)

## 2026-12-24 22:30 CST — DMRG Monitor Update
- `torus_12x4` chi=500: E0=-35.738376, E/N=-0.744550, trunc=7.28e-4, P_L=4.7004e-3, P_L_conn=1.4314e-3, Q_L=1.4544e-4, rss=615MB, t=1674.5s

## 2026-12-24 23:00 CST — DMRG Monitor Update
- `torus_12x4` chi=1000 [GEOMETRY COMPLETE]: E0=-35.971810, E/N=-0.749413, trunc=7.10e-4, P_L=4.8130e-3, P_L_conn=1.5513e-3, Q_L=1.8507e-4, rss=1944MB, t=5313.6s

## 2026-12-24 23:10 CST — Phase 3 Analysis, Figures, and Submission Draft
- Built and ran `scripts/analyze_h15.py` (auto-selects `cyl_32x4_U8_tp-0.2.json` once `chi=1000` lands; currently uses `cyl_32x4_U8_tp-0.2.bak.json` through `chi=500` while PID `3534572` runs solo).
- Generated `results/h15_analysis_summary.json` and 3 figures in `figures/`:
  - `fig1_tori_and_dqmc_scaling.png`
  - `fig2_cylinder_pair_decay.png`
  - `fig3_charge_stripes_and_spin.png`
- Key findings:
  - Torus `P_L` scales cleanly as `O(1/N)` (`P_L * N ~ 0.21-0.24` DMRG, `0.14-0.17` DQMC); dropping `4x4` gives `Q_L(1/N->0) = -3.46e-5` (`r>=sqrt2`) and aspect-scaled `Q_L(r>=Lx/2sqrt2)` collapses to `2.07e-5` (`8x4`) and `1.99e-6` (`12x4`).
  - Cylinder `|C_d_conn(dx)|` decays rapidly with stripe-modulated sign flips; exponential decay is preferred by AIC on all windows with `r_min >= 3` (`xi ~ 0.88-1.09` on `24x4` at `chi=1000` / `trunc->0`), while forced power-law fits give `K_sc ~ 4.8-9.3 >> 2`.
  - All `Lx >= 8` geometries lock into period-4 half-filled charge stripes (`lambda_c = 4.00`, `Delta n ~ 0.025-0.030`) with an antiphase spin peak at `(3pi/4, pi)` reaching `S_z = 0.941` (`12x4` torus) and `1.161` (`24x4` cylinder).
- Drafted `H15_SUBMISSION_DRAFT.md` in OpenRSI Physics Commons PC-4354 format (ready for review; will refresh `32x4` row/figures once solo `chi=1000` finishes).
