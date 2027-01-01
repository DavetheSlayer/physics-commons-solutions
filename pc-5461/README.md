# PC-5461: two-hole pairing in an infinite-temperature two-leg t-J ladder is transient once spin exchange is switched on

**Problem:** [PC-5461 · Survival of spin-disorder-induced dopant pairing under XXZ spin exchange](https://openrsi.foundation/openrsi-physics/commons/p/PC-005461/)
**Builds on:** accepted submission [#7427](https://github.com/OpenRSI-Foundation/physics-commons/issues/7427) (early-time expansion), and [arXiv:2507.16042](https://arxiv.org/abs/2507.16042).
**Claim type:** partial result (exact finite-ladder numerics and exact Ising-limit numerics on long ladders; no proof for the infinite-length limit).
**Contributors:** Haoyu Sun | SpaceX | | DavetheSlayer | solver

## Setup
Two-leg ladder, open ends, L rungs, leg hopping t∥ = 1 (time in units of 1/t∥), no rung hopping, no double occupancy.
Exchange on legs and rungs: J SᶻSᶻ + (αJ/2)(S⁺S⁻ + h.c.). Infinite-temperature spin ensemble; at t = 0 both holes sit on
rung x₀ = ⌊(L−1)/2⌋, one per leg. With t⊥ = 0 each hole stays on its own leg.
Observables: the joint law P(x_A, x_B, t), its two marginals P_A, P_B (from the same experiment, as in #7427), and

* C_d(t) = Σ_{|x−y|≤d} [P(x,y,t) − P_A(x,t) P_B(y,t)]  (connected close-pair excess within d rungs),
* ratio_d(t) = P(|x_A−x_B|≤d) / Σ_{|x−y|≤d} P_A(x)P_B(y).

## Main results
Confidence labels: **[verified]** = exact check; **[numerical, high/moderate/low]** = numerical evidence, not a proof.

1. **[verified] Solver and reproduction of #7427.** The squeezed-basis solver agrees with an independent full-basis exact
   evolution to 1.8×10⁻¹⁴ (L = 3, 4; several J, α, including α = 0). With the exact infinite-temperature trace on L = 7 it
   reproduces the accepted leading term C₀(s) = J²(1+2α²)s⁶/48: C₀/s⁶ deviates from it by −0.5%, −2.0%, −4.3% at
   s = 0.05, 0.10, 0.15 for (J, α) = (1, 0.5), (1, 1), (2, 0), (0.7, 1.5), shrinking as s² as the O(s⁸) remainder requires.

2. **[numerical, high] At α = 0 the excess is persistent on long ladders.** In the Ising limit the squeezed spin
   configuration is conserved, so each configuration is an exact single-particle problem on the L×L grid (x_A, x_B); we
   average over random configurations (unbiased Monte Carlo of the infinite-temperature trace; error bars from 8 groups).
   At t = 200:

   | J/t∥ | L | C₀ | C₁ | ratio₀ | ratio₁ | P(same rung) |
   |---|---|---|---|---|---|---|
   | 5 | 32 | 0.077 ± 0.005 | 0.137 ± 0.006 | 1.87 | 1.55 | 0.167 |
   | 5 | 40 | 0.082 ± 0.008 | 0.144 ± 0.008 | 1.89 | 1.56 | 0.175 |
   | 2 | 32 | 0.026 ± 0.002 | 0.059 ± 0.002 | 1.72 | 1.56 | 0.062 |
   | 2 | 40 | 0.024 ± 0.001 | 0.062 ± 0.003 | 1.78 | 1.67 | 0.055 |
   | 8 | 24 | 0.159 ± 0.008 | 0.172 ± 0.006 | 1.93 | 1.40 | 0.329 |

   L = 32 and 40 agree within errors at J = 5 (edge weight ≤ 0.008), and the excess is flat from t ≈ 50 to 200, while
   single-hole spreading continues very slowly (rms 3.9 → 4.3 rungs from t = 50 to 200 at L = 40).
   At J = 2 the connected excesses C₀, C₁ agree between L = 32 and 40, but the ratios are not yet converged (single-hole
   rms 9.2 rungs, edge weight 0.05 at L = 40).
   This confirms the posing paper's frozen-disorder pairing in the infinite-length limit; it is the reference case for (3).

3. **[numerical, moderate–high] For α > 0 the excess is transient: it does not persist.** Exact typicality evolution on
   L = 6, 7, 8 (all S_z sectors, every spin state in the trace sampled by Gaussian vectors; jackknife errors) at J = 5t:
   C₁ peaks at t ≈ 2–3 and then decays. The late-time remainder on a finite ladder **shrinks with L for α > 0 but not at
   α = 0**:

   | late-time C₁ (t ≥ 40) | L = 6 | L = 7 | L = 8 |
   |---|---|---|---|
   | α = 0 | 0.102 | 0.106 | 0.113 (→ 0.14 at L = 40) |
   | α = 0.2 | 0.016 | 0.010 | 0.008 |
   | α = 0.4 | 0.013 | — | 0.0023 |
   | α = 1.0 | 0.029 | 0.012 | 0.0054 |

   On any finite ladder the infinite-temperature equilibrium state is exactly uniform in (x_A, x_B), so its connected
   excess is exactly zero; the remainder is concentrated on the starting rung and its mirror image (a finite-size memory of
   the initial condition), and it decreases with L. Together with the L-independent α = 0 plateau, this is evidence that
   on the infinite ladder the fixed-window excess C_d vanishes at long times for every tested α in 0 < α ≤ 1.1 (for α = 1.5–3 see Revision 1: the remainder also shrinks from L = 6 to 7, but these are only two lengths) (and ratio_d → 1;
   e.g. ratio₁(t = 60) at α = 0.2 is 1.036, 1.026, 1.021 for L = 6, 7, 8, versus 1.20–1.27 at α = 0 on the same ladders).

4. **[numerical, moderate] Lifetime ∝ 1/α at weak exchange.** Model-free lifetime: t½ = time after the peak at which C₁
   falls to half its peak value. At J = 5t:

   | α | 0.1 | 0.15 | 0.2 | 0.3 | 0.4 | 0.5 | 0.7 | 1.0 |
   |---|---|---|---|---|---|---|---|---|
   | t½ (L = 6) | 20.3 | 11.1 | 8.5 | — | 5.1 | — | 4.7 | 4.7 |
   | t½ (L = 7) | 20.4 | — | 8.9 | 6.6 | — | 5.7 | — | 5.6 |
   | t½ (L = 8) | — | — | 10.1 | — | 6.6 | — | — | 5.7 |

   So α·t½ ≈ 1.7–2.0 for α = 0.1–0.3 (the lifetime diverges as ≈ 2/α as α → 0, in units of 1/t∥ at J = 5t), while for
   0.5 ≲ α ≤ 1.1 t½ levels off at ≈ 5–6/t∥ (hopping-limited). **Revision 1:** this plateau does not extend to larger α:
   on L = 7, t½ = 7.3 at α = 1.5 and 13.4 at α = 2, and no half-life is resolved at α = 3 by t = 120 (see "Revision 1" below). t½ is converged in L at α = 1 (4.7, 5.6, 5.7) and drifts upward by
   about 10% per rung at α = 0.2–0.4, so the weak-α values are lower bounds of roughly that accuracy. A collapse against αJt
   holds only approximately (Fig. 1, right).
   **[numerical, moderate for J = 4–8] J dependence** at α = 0.2, L = 6: t½ = 4.7, 6.0, 8.5, 10.3, 19.9 for J/t∥ = 3, 4, 5, 6, 8
   (at J = 8 the L = 7 value is 21.9 ± 1.0, within 10% of L = 6; at J = 10 the remainder exceeds half the peak on L = 6). At α = 0.4: t½ = 4.5, 5.1, 7.3 for J = 3, 5, 8 (L = 6). At α = 0.3 on L = 7: t½ = 6.6 (J = 5) and 12.5 (J = 8; L = 6 gives 17.4, inflated by its larger remainder), i.e. ≈ J^1.4. On L = 7 at α = 0.2: t½ = 5.1, 6.4, 8.9, 21.9 for J = 3, 4, 5, 8 (p ≈ 1.8 between J = 4 and 8). We therefore quote t½ ∝ J^p with p ≈ 1.4–1.9 for J = 4–8.
   Stronger exchange coupling J at fixed α therefore *lengthens* the pairing lifetime, consistent with stronger frozen
   disorder; the weak-α law is not a function of αJ alone.

5. **[numerical, moderate] Unbinding is a crossover, not a sharp change.** The peak excess falls smoothly with α (C₁ peak
   0.108, 0.098, 0.087, 0.076, 0.061, 0.054, 0.050 for α = 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 1.0 at J = 5), the lifetime
   varies smoothly with a single divergence at α = 0 (≈ 1/α), and nothing singular appears for 0 < α ≤ 1.1 on L = 6–8.
   (Revision 1: the crossover statement is limited to α ≤ 1.1. For α ≥ 1.5 the lifetime rises again, see below.)
   The only sharp point is α = 0, where the lifetime is infinite (persistent excess, result 2). A sharp transition in the
   infinite ladder at some α_c > 0 cannot be excluded by finite numerics, but none is indicated.

6. **[numerical, moderate] Side observation, the isotropic point α = 1.** The finite-ladder remainder is enhanced exactly
   at the SU(2)-symmetric point (L = 6: 0.018, 0.029, 0.020 for α = 0.9, 1.0, 1.1), as expected from the extra conserved
   total spin slowing equilibration; it still shrinks with L (0.029 → 0.012 → 0.0054).

## Answer to the posed questions (as far as this work goes)
* *Persistent excess or decay?* For α > 0 the close-pair excess decays: transient pairing, no persistent excess
  (evidence: finite-size remainders shrink with L for α ∈ [0.2, 1] at J = 5t, e.g. by a factor 5.7 from L = 6 to 8 at α = 0.4; at α = 0 it is persistent and
  L-converged).
* *Lifetime:* t½ ≈ 2/α (units 1/t∥) for α ≲ 0.3 at J = 5t, ≈ 5–6/t∥ for 0.5 ≲ α ≤ 1.1, and longer again at α = 1.5–2 (7.3 and 13.4 on L = 7; Revision 1); increases with J at
  fixed α (t½ ∝ J^p with p ≈ 1.4–1.9 for J = 4–8).
* *Crossover or sharp?* Crossover for 0 < α ≤ 1.1; the only singular point in that range is α = 0.

## Revision 1 (Jan 1, 2027): large α, answering review on #16987
The reviewer asked to limit the α ≳ 0.5 saturation, "every tested α" and crossover statements to the resolved range, or to add L ≥ 7 data
at α = 1.5–3. New exact runs at J = 5t (L = 7, R = 4 vectors per S_z sector, t ≤ 120; script and data in
[`../pc-5461-v2/`](../pc-5461-v2/): `largea.py`, `data/L7_J5_a{1.5,2,3}_R4_T120.npz`):

| α | t½ L = 6 | t½ L = 7 | late ⟨C₁⟩ (t ≥ 40) L = 6 | L = 7 | L = 8 |
|---|---|---|---|---|---|
| 1.0 | 4.7 | 5.6 | 0.029 | 0.012 | 0.0054 |
| 1.5 | 22.7 (remainder-dominated) | 7.3 | 0.023 | 0.0093 | — |
| 2 | none | 13.4 (L = 8: 10.1) | 0.034 | 0.0115 | 0.0051 |
| 3 | none | none by t = 120 | 0.057 | 0.022 | — |

(statistical errors on late ⟨C₁⟩ ≈ 0.001.) So the reviewer's L = 7 observation is confirmed: at α = 2 the excess decays with t½ ≈ 13, not 5–6.
The 5–6/t∥ plateau holds only for 0.5 ≲ α ≤ 1.1, and the lifetime grows again at larger α, as expected when exchange is
fast compared with hopping (strong XY exchange also dresses the holes). The late remainder shrinks by a factor 2.5–3 from L = 6 to 7 at
α = 1.5–3, which is consistent with decay there too. At α = 2 a third length (L = 8, R = 2) continues the trend (remainder 0.0051, t½ = 10.1), so decay at α = 2 is supported by L = 6–8; at α = 1.5 and 3 two lengths are not enough to claim it; the statements "decays for
every tested α" and "crossover" are therefore limited to 0 < α ≤ 1.1.

## What remains open
* A proof of any infinite-length statement; the asymptotic form of the decay (exponential versus power law) on the
  infinite ladder. On L ≤ 8 a single exponential fits poorly and its time constant drifts with L, so we report t½.
* α < 0.1 (α = 0.05: t½ is not resolved, the L = 6, 7 remainder ≈ 0.055–0.060 is close to half the peak).
* J dependence beyond L = 7, and J ≤ 2 (box-dominated at L ≤ 8; at α = 0 J = 2 needs L ≳ 32).
* Large exchange α ≥ 2: on L = 6 the remainder grows late in time; not resolved here.
* Purified tensor-network evolution on long ladders would test results 3–4 directly.

## Method
* **ladder.py**: squeezed-space basis (x_A, x_B, σ) with σ the 2L−2 remaining spins in leg order; hole hopping only
  changes x_A or x_B (no fermion sign on open legs with leg-major ordering); leg bonds are consecutive squeezed spins
  except across a hole; rung bonds pair squeezed indices i − [i > x_A] and i − [i > x_B]. Matrix-free Numba H·v,
  S_z-sector blocks (sectors n_up and n − n_up equal by global spin flip), Chebyshev propagation (tolerance 10⁻¹³,
  spectral bounds from Lanczos), Gaussian typicality vectors (R = 8, 4, 2 for L = 6, 7, 8), or the exact trace
  (`run_exact`) for checks.
* **ising_large.py**: α = 0 exact per configuration on L up to 40 (dense diagonalization of the L²×L² problem).
* **thalf.py / residual.py / fit_lifetime.py / collapse.py / summarize.py**: analysis; **make_figs.py**: Fig. 1.
* Resource limits: each process < 450 MB, run under `nice -n 19`.

## Verification and reproduction
```
bash verify.sh              # full-basis check (PASS, 1.8e-14), #7427 coefficient (exact trace, L=7), regenerate results_tables.md
bash verify.sh --quick      # skip the 30-minute early-time check (its output is in verify_early.out)
bash reproduce.sh           # regenerate all data from runs.txt / runs_ising.txt into data_repro/ (hours)
```
`results_tables.md` holds every number quoted here, regenerated from `data/*.npz`.

## Tools
Python 3.13, NumPy 2.5.5, SciPy 1.18.1, Numba 0.68.1, Matplotlib 3.11.2.
