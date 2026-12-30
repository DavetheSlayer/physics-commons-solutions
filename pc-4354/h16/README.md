# PC-4354 Block H16: Universal Charge-Gap Lower Bound for the 2D Repulsive Hubbard Model ($U \ge 14.62t$)

## Theorem

For the two-dimensional repulsive Hubbard model on the square torus $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$ of any side length $L \ge 4$, with arbitrary complex nearest-neighbor hopping amplitudes $|t_{ij}| = t > 0$ (arbitrary magnetic flux / Peierls phases), every charge sector $q \in \mathbb{Z}$ with $|q| \le L^2$, and every $U \ge 14.62t$:

$$
E(q) - E(0) \ge |q|\,\Bigl(0.43t + 0.48\,(U - 14.62t)\Bigr).
$$

In particular, the single-particle addition and removal gaps satisfy $\delta_+(U), \delta_-(U) \ge 0.43t + 0.48\,(U - 14.62t) > 0$, and every ground state of $H - \nu Q$ is at half filling ($Q = 0$) for all $|\nu| < 0.43t + 0.48\,(U - 14.62t)$.

## Comparison with Prior PC-4354 Results

| Result | Threshold $U_0$ | Base Gap at $U_0$ | Linear Slope | Lattice $L$ | Hopping $t_{ij}$ | Charge Sectors $q$ | Verifier |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **#5875** | $14.70t$ | $0.41t$ | $0.48$ | All $L \ge 4$ | Arbitrary complex $|t_{ij}|=t$ | All $|q| \le L^2$ | Python + C++ |
| **#6406** | $12.00t$ | $> 0$ | — | Even $L \ge 10000$ | Uniform real $t_{ij}=t>0$ ($B=0$) | $|q| = 1$ only | Restricted |
| **H16 (this work)** | **$14.62t$** | **$0.43t$** | **$0.48$** | **All $L \ge 4$** | **Arbitrary complex $|t_{ij}|=t$** | **All $|q| \le L^2$** | **100% pure Python 3 stdlib, zero float trust** |

## Reproduction

Requires only **Python 3.9+ standard library** (no external packages, no compiler):

```bash
python3 h16/verify_h16.py
```

All five verification stages execute in exact arbitrary-precision integer and rational (`fractions.Fraction` + `math.isqrt`) arithmetic with zero floating-point trust in any inequality check, and terminate with exit code `0` and `VERDICT: PROVED`.

### Verified Output Summary

- **Parameters:** $U_0 = 731/50 = 14.62$, $c = 327/5000 = 0.0654$, $\delta_d = 11/250 = 0.0440$, $R = 80$, $R_0 = 160$, $\varepsilon = 1/50000000$, $\lambda_{12} = 979068/100000$.
- **Stage 1 (12-site cluster):** All 8 $\mathbb{Z}_2^3$ blocks (924 states) strictly PD; all 12 sites distinct for all $L \ge 4$ (`0.43s`).
- **Stage 2 (vacancy/dimer/slope/ratios):** $c \le c_v(U_0)$, $\delta_d \le \min_{0\le d\le 6}\Delta_d(U_0) \ge 0.044089$, slope $\ge 0.48$, all 3,320 orbits verified (`0.17s`).
- **Stage 3 (tail allowance):** $\mathrm{CT}_{\mathrm{norm}} \le 3.293374$, $C_1 \le 14.590546$, $\varepsilon C_2 \le 0.115199$, $\eta \ge 0.437455$ (`3.80s`).
- **Stage 4 (charge gap):** $B_{\mathrm{tot}} \le 3.140874$, $\mathrm{gap}_0 \ge 0.430726 \ge 0.43$ (`4.37s`).
- **Stage 5 (Riccati octant):** All **13,202** displacement classes passed; worst $\nu = 0.298886$ at $(82, 74) < \eta = 0.437455$ (margin `0.138568`).
- **Runtime:** ~160s total CPU across 8 workers (689.05s wall time on a heavily loaded shared host; ~20–25s on an idle 8-core machine). Exit code `0`, `VERDICT: PROVED`.

## Files

- `verify_h16.py` — Standalone 100% Python 3 stdlib exact-integer/rational verifier (Stages 1–5).
- `cert_h16.json` — Exact integer/rational certificate ($U_0 = 731/50$, $c = 327/5000$, $\delta_d = 11/250$, $R = 80$, $R_0 = 160$, $\varepsilon = 1/50000000$, $\lambda_{12} = 979068/100000$, and 3,321 exact integer-scaled weights).
- `PROOF.md` — Complete, self-contained mathematical proof of all four universal tightenings and the five-stage verification architecture.
- `README.md` — Summary, benchmark comparison, and reproduction instructions.
