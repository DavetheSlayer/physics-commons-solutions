# RMPR 4.0.0-alpha.5 Research & Verification Trajectory — PC-91284 (Issue #11430)

## 1. Runtime & Project Initialization
- Executing runtime: RMPR `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).
- Scratch project initialized and activated in `/workspace/yang-mills/rmpr4/pc91284_work/` under `literature_enabled` standing policy.
- Inspected the exact problem statement (Issue #11430) and the proposers' fixed reference proofs (`DelicateNorman/barlow-reversals` commit `162c3c9685233e1fcab8c8d0e0ea3ee71289eec2` and `DelicateNorman/pc-90112` commit `a1f262af375703a815a37df032061a3d92273031`).

## 2. Counterexample Exploration (Disproof Screen)
- Tested whether a double-reversal cluster at exact `(n_r, d_r)` could be constructed by:
  1. Inserting `2*ex` oscillating equatorial layers (`0, 1, 0, ...`) and adjusting cap heights / box dimensions: inserting 2 layers into `T_r` increased slack `D - 6*2^(1/3)*n^(2/3)` by `+3.24`.
  2. Twin-plane re-entrant edge (TPRE) additions on the `K=2` 3-reversal cluster (`n = n_r - 4, D = d_r`): exhaustive empty-site coordination audit on `r = 4, 6` showed max empty-site degree is `4` (every single-particle or row addition increases deficit).
  3. All 1-facet and 2-facet shifts of the 14 `{111}` and `{100}` facets of `T_r` (`r = 4, 8`): every `{111}` shift increased slack by `>= +1.39`, `{100} -1` increased slack by `+1.51`, and `{100} +1` increased slack by `+0.625` while adding `+r^2` particles and `+2r` deficit.
  4. Asymmetric box-slice closed form: derived exact `|B_s| = -(s - M/2)^2 + (M^2 - 2 Q_2 + 2M)/4 + 1`, `P = M+3`, `Q = (M+3)/2`, showing `M_1 = M_2 = M_3` maximizes slice area at fixed perimeter.

## 3. Slack Decomposition & Discovery of the Euler-Midpoint Bound
- Decomposed `D(T_r) - 3n_r/R` layer-by-layer for `r = 4, 10, 40, 100, 1000` into Zhang-Cui shortfall `L_i`, planar slack `E_i`, and interface slack `J_i`.
- Observed `J = 0` identically on `T_r`, `sum L_i(T_r) -> 1.7531` (well below Zhang-Cui's `107/48 = 2.2292`), and `sum E_i(T_r) -> 7/16 = 0.4375` arising because each layer's hexagon aspect ratio matches the midpoint `z_i = (u+v)/2` rather than the endpoints `u, v`.
- Discovered and proved the exact triangular-lattice Euler identity `N1_dn - N2_up = N1_up - N2_dn = 3*chi(S)` for arbitrary finite subsets `S` of `L` (including holes and disconnected components).
- Coupled this identity with `A(-u) = B(u)` and sign-consistency of `b(s)` (`b(u) b(v) >= 0` whenever `0 not in (u, v)`) to eliminate the `chi`-dependence via `max((1-chi)b(u), (chi-1)b(v)) >= 0`, obtaining the unconditional midpoint planar bound `W_i >= 2 h(z_i) sqrt(m_i - 1/4) + (b(v)-b(u))/2`.

## 4. Closing the Outer-Branch Reversal Case & Exact `-3/2` Constant
- Hostile self-audit asked whether an HCP-like cluster with many outer-branch reversals could evade the midpoint bound.
- Derived the exact outer-branch reversal identity: `p = c A(s_*)`, `q = c B(s_*)`, `c b(s_*) = (b(v)-b(u))/2`, and `c^2 a(s_*) - a(z_i) = (1/4)(3/2 - |z_i| - ell/2)(3/2 - |z_i| + ell/2) >= 0`.
- Exact piecewise-quadratic midpoint quadrature (`bar_a - a(z) = -ell^2/12` on `[-1/2, 1/2]` and `+ell^2/24` on outer branches) yielded `sum_{L_hat > 0} L_hat <= 1/6 + 7/12 + 3/4 + o(1) = 3/2 + o(1)`, improving `107/48` to `3/2`, expanding the deficit plateau from `delta < 1/24` to `delta < 13/32`, cutting the bulk reversal bound from `11^(1/3) r^(1/3)` to `(9/4)^(1/3) r^(1/3)`, and proving global reversal localization.

## 5. Exact Verification & Bug Catch
- Built standalone zero-FP pure-stdlib verifier `verify_certificate.py` with 128-bit outward-rounded dyadic rational intervals (`math.isqrt` and `fractions.Fraction`).
- First run caught a sign typo in the negative outer-branch formula (`s2 = +ell/(4*c2)` instead of `-ell/(4*c2)`, because `b'(s) = +1/2` is even on both outer branches). Fixed and re-verified.
- Final verification: `python3 -I -B verify_certificate.py` exited `0` with **780 exact checks PASSED** and **8/8 adversarial negative controls PASSED**; `python3 -I -B -O verify_certificate.py` exited `2` (fail-closed).
