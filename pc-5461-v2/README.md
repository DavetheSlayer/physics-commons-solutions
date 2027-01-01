# PC-5461 v2 — hot two-leg t-J ladder: exchange-induced unbinding on longer ladders and at small α

Follow-up to [#16987](https://github.com/OpenRSI-Foundation/physics-commons/issues/16987) (folder [`pc-5461/`](https://github.com/DavetheSlayer/physics-commons-solutions/tree/27b73c827668445819582782f0b6312d93c8cc95/pc-5461)). Same model, solver and observables: two holes in an infinite-temperature two-leg t-J ladder (t⊥ = 0, XXZ exchange J(S^zS^z + α/2 (S^+S^- + h.c.)), units t∥ = 1), open BC, holes start on the central rung, exact Chebyshev evolution with dynamical typicality over all S_z sectors (`../pc-5461/ladder.py`, verified against full-basis evolution to 1.8×10⁻¹⁴ in v1).

**Status: partial result (exact numerics on finite ladders, L ≤ 10 rungs; no proof).**

## What is new in v2
1. Ladders of 9 and 10 rungs (v1 stopped at 8) and small exchange α = 0.0125–0.1.
2. A normalised observable that separates the exchange-induced decay from the α = 0 transient:
   D(t) = C₁^α(t) / C₁^{α=0}(t) at the same L and J, where C₁ = P(|x_A − x_B| ≤ 1) − (product of marginals) is the close-pair excess of v1.
   The exchange-induced lifetime is t_D = time at which D = 1/2.
3. A reframing of v1's J dependence (see claim 4).

## Claims (J = 5t unless stated)

| # | Claim | Confidence |
|---|---|---|
| 1 | For 0.15 ≤ α ≤ 0.4 the exchange-induced lifetime is length-converged and obeys t_D ≈ 1.2/α | high |
| 2 | At α = 0.1, t_D is converging slowly (−2% from L = 9 to 10); α·t_D ≈ 1.45 ± 0.1 | moderate |
| 3 | The decay of D is exponential (stretched exponent β → 1 with L), not a power law | moderate |
| 4 | The exchange-induced half-life does not depend on J for J = 3–8 at α = 0.2; v1's J^1.4–1.9 growth of t½(C₁) is a property of the α = 0 reference and of a slower late tail | moderate-to-high (L = 6–8) |
| 5 | For α < 0.1 the lifetime grows faster than 1/α on accessible ladders, but this excess shrinks with L; 1/α versus 1/α² (golden rule) is **not settled** | open |

### 1. Length convergence of the lifetime

t_D (units 1/t∥). L = 9 values combine two independent typicality seeds; the seed-to-seed spread at L = 9 is 0.4% (α = 0.05), 6% (α = 0.1), 1% (α = 0.2), 0.7% (α = 0.4).

| α | L = 6 | L = 7 | L = 8 | L = 9 | L = 10 | α·t_D (largest L) |
|---|---|---|---|---|---|---|
| 0.05 | 149* | 95.7 | 80.1 | 59.6 | running | 2.98 (not converged) |
| 0.1 | 17.9 | 17.1 | 16.1 | 14.9 | 14.6 | 1.46 |
| 0.2 | 6.00 | 5.99 | 6.21 | 6.04 | running | 1.21 |
| 0.3 | 4.02 | 3.62 | 3.69 | — | — | 1.11 |
| 0.4 | 2.85 | — | 2.92 | 2.90 | — | 1.16 |

\* first crossing; at L = 6 the finite-size floor of D is ≈ 0.55, so D re-crosses 1/2 only at t ≈ 350.
α = 0.025 and 0.0125: D stays above 1/2 up to t = 300–600 on L = 6–8 (D(296) ≈ 0.66 at L = 8, α = 0.025).

The v1 model-free half-life of C₁ itself drifted upward with L (e.g. α = 0.2: 8.5, 8.9, 10.1, 11.1 for L = 6–9) because it mixes the exchange-induced decay with the finite-size evolution of the α = 0 reference; D removes most of that drift.

### 2. α scaling
Effective exponent ν in t_D ∝ α^−ν between neighbouring α:

| α window | L = 6 | L = 7 | L = 8 | L = 9 |
|---|---|---|---|---|
| 0.2–0.4 | 1.07 | — | 1.09 | 1.06 |
| 0.1–0.2 | 1.58 | 1.51 | 1.38 | 1.30 |
| 0.05–0.1 | 3.06 | 2.49 | 2.31 | 2.00 |

ν ≈ 1 is length-stable for α ≥ 0.2. Below, ν_eff > 1 but decreases with every added rung, so the infinite-ladder small-α law cannot be read off: the data are compatible with ν → 1 (the α ≥ 0.2 law continuing) and with a crossover to golden-rule ν = 2 once αJ ≪ t∥. This is the main open point.

### 3. Decay form
- Local power-law exponent p_eff = −d ln D / d ln t keeps growing with t and with L (α = 0.1, L = 10: 0.19, 0.30, 0.52, 0.65, 0.84, 0.86 on windows 2–4–8–16–32–64–120; at the last window 0.66, 0.80, 0.86 for L = 8, 9, 10). A pure power law would give a constant p_eff.
- Fit D = exp[−(t/τ)^β] on 2 ≤ t ≤ 4/α: β = 0.89, 0.87, 0.92, 0.94, 0.95 (α = 0.1, L = 6–10); 0.91, 0.95, 1.01, 1.00 (α = 0.2, L = 6–9); 1.01–1.07 (α = 0.3); 1.05–1.14 (α = 0.4). α·τ ≈ 1.9–2.0 for α = 0.2–0.4.
- Late-time flattening of D is a finite-size floor that shrinks with L (α = 0.4: D(64) = 0.132, 0.021, 0.006 for L = 6, 8, 9).
Conclusion: within ~10% the converged part of the decay is exponential with rate ≈ 0.5α (in t∥ units); a power-law tail is disfavoured on the accessible window (t ≲ 4/α). Slower-than-exponential tails at much later times cannot be excluded by finite ladders.

### 4. J dependence
t at which D reaches 1/2 / 0.35 / 0.25, α = 0.2:

| L | J = 3 | J = 4 | J = 5 | J = 6 | J = 8 |
|---|---|---|---|---|---|
| 6 | 5.87 / 8.89 / 15.8 | 7.11 / 9.28 / 11.2 | 6.00 / 8.89 / 16.9 | 6.29 / 9.15 / 17.6 | 6.31 / 12.4 / (floor) |
| 7 | 6.63 / 9.51 / 11.9 | 6.19 / 9.07 / 11.7 | 5.99 / 8.95 / 13.6 | — | 6.90 / 12.5 / 22.9 |
| 8 | 6.67 / 9.35 / 12.1 | 6.58 / 9.12 / 12.1 | 6.21 / 9.38 / 13.2 | 6.51 / 9.78 / 15.4 | 6.47 / 11.0 / 20.8 |

The half-life t_D is J-independent within ±8% (power-law fit exponent −0.03 at L = 8). The slower part (D = 0.25) grows at J ≥ 6 (exponent ≈ 0.55 between J = 3 and 8 at L = 8). At α = 0.3, t(D = 0.35) = 6.07 at both J = 5 and 8 (L = 8). At larger α and J the early D curve is non-monotonic (peak of C₁ shifts), so the D = 1/2 crossing there (e.g. α = 0.3, J = 8: 2.3) measures that shift rather than decay.
**Reframing of v1:** #16987 reported t½(C₁) ∝ J^1.4–1.9 at α = 0.2. That statement about C₁ stands, but the exchange-induced part of the decay carries essentially no J dependence; the J growth of t½(C₁) comes from the α = 0 reference (whose own relaxation and plateau depend on J) and from the slower late tail.

## Method notes
- Runs (queue scripts kept verbatim as run in the working folder; they write v2/data/*.npz, copied here to data/): `q1.txt`–`q7.txt` (lines "L R tmax J alpha single threads dt [seed]"), run by `queue2.sh` / `queue3.sh`; L = 10 in complex64 ("single"), checked against complex128 with the same seed on L = 7, α = 0.2, t ≤ 40: max |ΔC₁| = 3×10⁻⁹ (`check_single.py`). Peak RSS ≈ 260 MB (L = 9).
- Analysis: `an2.py` (loading, D(t), t_D), `report.py`, `levels.py`, `slopes.py`, `dtab.py`, `seeds.py`. Raw outputs: `results_v2.md`. v1 data (L ≤ 8 reference runs) is read from `../pc-5461/data/`.
- Typicality: R random vectors per S_z sector (R = 8, 4, 2, 1 for L = 6, 7, 8, 9–10); two seeds at L = 9.

## Open
- α < 0.1 in the infinite ladder (1/α vs 1/α²): needs L ≥ 12 (beyond exact methods here; TEBD/purification or Bridges-2).
- L = 10 at α = 0.05, 0.2, 0.4 were still running at submission; they will be added if they change anything.
- A proof of any of the above.
