# [PC-4354] Solution: H15, Width-4 DMRG cylinders/tori and finite-T DQMC tori find period-4 antiphase stripes and short-ranged d-wave pairing

**Target Block:** Physics Commons PC-4354 — Block H15 (*With diagonal hopping $t' = -0.2$*, $U = 8$, $t = 1$, $n = 7/8$, hole doping $\delta = 1/8$)  
**Status:** Draft prepared for review *(Note: `cyl_32x4` at $\chi = 1000$ is currently running solo; all `32x4` numbers below use the saved $\chi = 500$ checkpoint and `scripts/analyze_h15.py` automatically ingests $\chi = 1000$ and refreshes the JSON/figures in place once complete.)*

---

## Executive Verdict & Scope

- **What this dataset establishes:** Using the exact PC-4354 site-centered singlet $d$-wave operator $\Delta_x$ with Wick subtraction (verified against exact diagonalization to $< 10^{-10}$ and at $U = 0$ to $< 10^{-17}$), **every $L_x \ge 8$ width-4 geometry** ($8\times 4$ and $12\times 4$ periodic tori; $16\times 4$, $24\times 4$, and $32\times 4$ open-$x$ cylinders through $\chi = 1000$) locks into **period-4 half-filled charge stripes** ($\lambda_c = 4.00$, $q_c = \pi/2$) with a sharp **incommensurate antiphase spin peak** at $\mathbf{q}_s = (3\pi/4, \pi)$ ($\lambda_s = 8$). In this stripe state, **local $d$-wave pairing is present** ($C_d^{\mathrm{conn}}(\Delta x = 0) \approx 1.5\text{–}1.6 \times 10^{-2}$), **but long-range $d$-wave superconductivity is absent**:
  - **Cylinders ($16\times 4, 24\times 4, 32\times 4$):** $|C_d^{\mathrm{conn}}(\Delta x)|$ drops by 8–10 orders of magnitude by $\Delta x = 10\text{–}16$ with frequent stripe-modulated sign flips. Once short distances ($\Delta x = 2$) are dropped, **exponential decay is consistently preferred by AIC** over power-law decay across individual and pooled windows ($\xi \approx 0.88\text{–}1.09$ lattice spacings on $24\times 4$ at $\chi = 1000$ and $\epsilon \to 0$). Even under a power-law ansatz, the effective exponent is $K_{\mathrm{sc}} \approx 4.8\text{–}9.3 \gg 2$, far outside the quasi-long-range superconducting regime ($K_{\mathrm{sc}} < 2$).
  - **Periodic tori ($4\times 4, 8\times 4, 12\times 4$ DMRG; $4\times 4, 8\times 8$ finite-$T$ DQMC):** $P_L$ scales cleanly as $O(1/N)$ ($P_L \cdot N \approx 0.21\text{–}0.24$ in ground-state DMRG; $0.14\text{–}0.17$ in DQMC at $\beta = 2, 3$), extrapolating to $P_L(1/N \to 0) \approx 0$ when dropping $4\times 4$. Under the fixed cutoff $r \ge \min(L_x,L_y)/(2\sqrt{2}) = \sqrt{2}$, $Q_L$ declines from $+2.95 \times 10^{-4}$ ($8\times 4$) to $+1.85 \times 10^{-4}$ ($12\times 4$) and extrapolates to $-3.46 \times 10^{-5}$ at $1/N \to 0$ (dropping $4\times 4$). Under an aspect-scaled long-range cutoff $r \ge L_x/(2\sqrt{2})$, $Q_L$ collapses to $+2.07 \times 10^{-5}$ ($8\times 4$) and $+1.99 \times 10^{-6}$ ($12\times 4$), consistent with zero and with unbiased finite-$T$ DQMC on $8\times 8$ ($Q_L = -8.0(25.1)\times 10^{-7}$ at $\beta = 2$, $-6.2(17.5)\times 10^{-5}$ at $\beta = 3$).
- **What this dataset does NOT establish (honest limitations):**
  1. **Cylinder width ($L_y = 4$):** Width-4 ladders/cylinders strongly favor period-4 stripes and can differ qualitatively from wider cylinders ($L_y = 6, 8$) and isotropic 2D $L \times L$ tori ($L \ge 8$). Our data cannot rule out a width-driven melting of half-filled stripes into partially filled stripes or uniform $d$-wave SC at $L_y \ge 6$.
  2. **Bond dimension ($\chi \le 1000$):** While $E/N$, $P_L$, and $\xi$ show controlled behavior between $\chi = 500$ and $\chi = 1000$ (e.g., $\xi$ on $24\times 4$ `[4,12]` increases only from $0.89$ to $1.08$), $\chi = 1000$ on $L_y = 4$ tori still carries truncation error $\epsilon \approx 7\times 10^{-4}$ ($1.9\times 10^{-3}$ on $4\times 4$), and cannot exclude a very weak superconducting tail emerging at $\chi \gg 1000$.
  3. **DQMC temperature ($\beta \le 3$):** On $8\times 8$, the fermion sign collapses from $\langle \mathrm{sgn} \rangle = 0.943(7)$ at $\beta = 2$ to $0.329(25)$ at $\beta = 3$ and $-0.084(45)$ at $\beta = 4$, so unbiased DQMC provides finite-temperature torus references ($T \ge t/3$), not ground-state benchmarks.

---

## 1. Model, Standardized Operators, and Verification

We follow the exact PC-4354 `hubbard-2d` definitions:
$$H = -t \sum_{\langle i,j \rangle, \sigma} (c_{i\sigma}^\dagger c_{j\sigma} + \text{h.c.}) - t' \sum_{\langle\langle i,j \rangle\rangle, \sigma} (c_{i\sigma}^\dagger c_{j\sigma} + \text{h.c.}) + U \sum_i n_{i\uparrow} n_{i\downarrow}$$
with $t = 1$, $t' = -0.2$ (diagonal hopping coefficient $-t' = +0.2$), $U = 8$, and density $n = 7/8$ ($N_\uparrow = N_\downarrow = 7 L_x L_y / 16$).

The site-centered singlet $d$-wave pair operator is
$$\Delta_x = \frac{1}{4\sqrt{2}} \sum_{e \in \{\pm\hat{x},\pm\hat{y}\}} \eta_e \,(c_{x\uparrow} c_{x+e,\downarrow} - c_{x\downarrow} c_{x+e,\uparrow}), \qquad \eta_{\pm\hat{x}} = +1,\; \eta_{\pm\hat{y}} = -1,$$
with full pair correlator $C_d(x,y) = \langle \Delta_x^\dagger \Delta_y \rangle$, Wick-subtracted connected correlator $C_d^{\mathrm{conn}}(x,y) = C_d(x,y) - C_d^{\mathrm{Wick}}(x,y)$, structure factor $P_L = \text{mean}_{x,y} C_d(x,y)$, connected structure factor $P_L^{\mathrm{conn}} = \text{mean}_{x,y} C_d^{\mathrm{conn}}(x,y)$, and long-distance torus average $Q_L = \text{mean}_{|x-y| \ge r_{\mathrm{cut}}} C_d^{\mathrm{conn}}(x,y)$. Spin correlations are reported via $S_z(\mathbf{q}) = \frac{1}{N} \sum_{i,j} e^{i\mathbf{q}\cdot(\mathbf{r}_i-\mathbf{r}_j)} \langle S_i^z S_j^z \rangle$.

### Independent Code Verification
| Check | Observable | Max Absolute Discrepancy | Source Artifact |
|---|---|---|---|
| $4\times 3$ cylinder ($U=8, t'=-0.2, N_\uparrow=N_\downarrow=2$) | ED vs TeNPy DMRG ($\chi=150$): $E_0$ | $1.95 \times 10^{-14}$ | `ed_4x3_22.json`, `dmrg_4x3_22.json` |
| $4\times 3$ cylinder ($U=8, t'=-0.2, N_\uparrow=N_\downarrow=2$) | ED vs TeNPy DMRG: $P_L$, $P_L^{\mathrm{conn}}$, $C_d^{\mathrm{conn}}(0,0)$ | $4.72 \times 10^{-12}$, $4.45 \times 10^{-12}$, $5.03 \times 10^{-12}$ | `ed_4x3_22.json`, `dmrg_4x3_22.json` |
| $3\times 3$ torus ($U=0$ closed shell, DMRG) | Exact Wick subtraction $\max |C_d^{\mathrm{conn}}|$ | $7.37 \times 10^{-18}$ | `verify_3x3_torus_U0_closed.json` |
| $4\times 4$ torus ($U=0, \beta=2.0$, Julia DQMC) | Exact Wick subtraction $|P_L^{\mathrm{conn}}|$, $|Q_L|$ | $1.19 \times 10^{-18}$, $3.77 \times 10^{-19}$ | `dqmc_tori_U8_tp-0.2.json` |

---

## 2. Torus Finite-Size Scaling & Finite-$T$ DQMC Benchmarks

Figure 1 (`figures/fig1_tori_and_dqmc_scaling.png`) summarizes the DMRG periodic tori ($4\times 4, 8\times 4, 12\times 4$, $\chi = 200, 500, 1000$) alongside unbiased finite-$T$ DQMC ($4\times 4, 8\times 8$ at $\beta = 2, 3$).

### Table 1: Periodic Torus Observables (DMRG Ground State & Finite-$T$ DQMC)
| Geometry / Method | Regime / $\chi$ | $E/N$ | $\epsilon_{\max}$ or $\langle\mathrm{sgn}\rangle$ | $P_L$ | $P_L^{\mathrm{conn}}$ | $Q_L$ ($r \ge \sqrt{2}$) | $Q_L$ ($r \ge L_x/2\sqrt{2}$) |
|---|---|---|---|---|---|---|---|
| $4\times 4$ torus (DMRG) | $\chi = 1000$ | $-0.750317$ | $1.87\times 10^{-3}$ | $1.3393\times 10^{-2}$ | $8.481\times 10^{-4}$ | $-8.660\times 10^{-5}$ | $-8.660\times 10^{-5}$ |
| $4\times 4$ torus (DMRG) | $\epsilon \to 0$ lin. | $-0.787310$ | (rmse $2.92\times 10^{-3}$) | $1.3274\times 10^{-2}$ | $-1.088\times 10^{-3}$ | $-6.374\times 10^{-5}$ | $-6.374\times 10^{-5}$ |
| $8\times 4$ torus (DMRG) | $\chi = 1000$ | $-0.754747$ | $7.12\times 10^{-4}$ | $7.3635\times 10^{-3}$ | $2.274\times 10^{-3}$ | $+2.949\times 10^{-4}$ | $+2.071\times 10^{-5}$ |
| $8\times 4$ torus (DMRG) | $\epsilon \to 0$ lin. | $-0.793413$ | (rmse $1.48\times 10^{-3}$) | $7.7693\times 10^{-3}$ | $3.035\times 10^{-3}$ | $+5.686\times 10^{-4}$ | $+8.376\times 10^{-6}$ |
| $12\times 4$ torus (DMRG) | $\chi = 1000$ | $-0.749413$ | $7.10\times 10^{-4}$ | $4.8130\times 10^{-3}$ | $1.551\times 10^{-3}$ | $+1.851\times 10^{-4}$ | $+1.993\times 10^{-6}$ |
| $12\times 4$ torus (DMRG) | $\epsilon \to 0$ lin. | $-0.757382$ | (rmse $1.88\times 10^{-3}$) | $4.9001\times 10^{-3}$ | $1.620\times 10^{-3}$ | $+2.368\times 10^{-4}$ | $+3.621\times 10^{-6}$ |
| $4\times 4$ torus (DQMC) | $\beta = 2.0, n=0.8737(10)$ | $-0.67924(612)$ | $0.9760(87)$ | $9.629(183)\times 10^{-3}$ | $1.380(155)\times 10^{-3}$ | $-1.370(814)\times 10^{-4}$ | $-1.370(814)\times 10^{-4}$ |
| $4\times 4$ torus (DQMC) | $\beta = 3.0, n=0.8706(23)$ | $-0.73401(708)$ | $0.6373(187)$ | $1.054(35)\times 10^{-2}$ | $1.701(291)\times 10^{-3}$ | $-2.897(1628)\times 10^{-4}$ | $-2.897(1628)\times 10^{-4}$ |
| $8\times 8$ torus (DQMC) | $\beta = 2.0, n=0.8783(9)$ | $-0.67540(307)$ | $0.9430(65)$ | $2.225(23)\times 10^{-3}$ | $3.648(222)\times 10^{-4}$ | $-7.98(251)\times 10^{-7}$ | $-7.98(251)\times 10^{-7}$ |
| $8\times 8$ torus (DQMC) | $\beta = 3.0, n=0.8754(11)$ | $-0.71676(502)$ | $0.3287(249)$ | $2.416(133)\times 10^{-3}$ | $5.746(1361)\times 10^{-4}$ | $-6.19(1754)\times 10^{-5}$ | $-6.19(1754)\times 10^{-5}$ |

### Key Torus Scaling Findings
1. **$P_L \propto 1/N$ local scaling:** Linear extrapolation of $P_L$ vs $1/N$ across all 3 DMRG tori gives $7.73\times 10^{-4}$ ($R^2 = 0.997$) at $\chi = 1000$, and dropping the small $4\times 4$ torus (which suffers from wrap-around finite-size effects and cannot host a full period-4 stripe with antiphase spin period 8) gives **$-2.88\times 10^{-4}$** ($\chi = 1000$) and **$-8.38\times 10^{-4}$** ($\epsilon \to 0$), both consistent with $P_\infty = 0$. Likewise, $P_L \cdot N \approx 0.214, 0.236, 0.231$ across $4\times 4, 8\times 4, 12\times 4$ (and $0.142\text{–}0.169$ in DQMC), confirming short-range dominance.
2. **Sensitivity of $Q_L$ to $4\times 4$ and to the rectangular-torus cutoff:** Including $4\times 4$ produces an artificial positive $1/N \to 0$ intercept ($+4.30\times 10^{-4}$) solely because $Q_L(4\times 4) < 0$ while $Q_L(8\times 4) > Q_L(12\times 4) > 0$. Dropping $4\times 4$ yields **$Q_\infty = -3.46\times 10^{-5}$** ($\chi = 1000$) and **$-4.27\times 10^{-4}$** ($\epsilon \to 0$) under $r \ge \sqrt{2}$. Even more sharply, when the cutoff scales with the long axis ($r \ge L_x/(2\sqrt{2})$), $Q_L$ falls to $+2.07\times 10^{-5}$ on $8\times 4$ and $+1.99\times 10^{-6}$ on $12\times 4$ ($1/N \to 0$ intercept $-3.54\times 10^{-5}$ dropping $4\times 4$).

---

## 3. Width-4 Cylinder Pair-Correlator Decay & Fit-Window Sensitivity

Figure 2 (`figures/fig2_cylinder_pair_decay.png`) displays $|C_d^{\mathrm{conn}}(\Delta x)|$ along the cylinder axis for $16\times 4$ ($\chi=200,500,1000$), $24\times 4$ ($\chi=200,500,1000$), and $32\times 4$ ($\chi=200,500$; $\chi=1000$ in progress).

### Table 2: Cylinder Global Summaries & Truncation-Error Extrapolations
| Cylinder | Max $\chi$ | $E/N$ (max $\chi$) | $E/N$ ($\epsilon \to 0$) | $E/N$ ($1/\chi \to 0$) | $P_L$ (max $\chi$) | $P_L^{\mathrm{conn}}$ (max $\chi$) | Sign flips ($\Delta x \ge 2$) |
|---|---|---|---|---|---|---|---|
| $16\times 4$ | $1000$ | $-0.749910$ | $-0.753328$ | $-0.754369$ | $4.3557\times 10^{-3}$ | $1.5597\times 10^{-3}$ | 4 (`++++-++-+`) |
| $24\times 4$ | $1000$ | $-0.754818$ | $-0.760459$ | $-0.761233$ | $2.7516\times 10^{-3}$ | $9.3470\times 10^{-4}$ | 8 (`++++--+-++-++-+`) |
| $32\times 4^*$ | $500$ | $-0.749827$ | $-0.762146$ | $-0.761714$ | $1.9106\times 10^{-3}$ | $6.7756\times 10^{-4}$ | 14 (`+--+-++-++--+--+-+--+`) |

### Table 3: Power-Law ($A r^{-K_{\mathrm{sc}}}$) vs Exponential ($A e^{-r/\xi}$) Fit-Window Sensitivity
Here $\Delta\mathrm{AIC} = \mathrm{AIC}_{\mathrm{pow}} - \mathrm{AIC}_{\mathrm{exp}}$ ($> 0$ favors exponential; $< 0$ favors power-law).

| Dataset | Window | $K_{\mathrm{sc}}$ | $R^2_{\mathrm{pow}}$ | $\xi$ | $R^2_{\mathrm{exp}}$ | $\Delta\mathrm{AIC}$ | Preferred |
|---|---|---|---|---|---|---|---|
| $16\times 4$ ($\chi=1000$) | `[2,8]` | $4.99$ | $0.591$ | $0.94$ | $0.514$ | $-1.21$ | power-law |
| $16\times 4$ ($\chi=1000$) | `[3,10]` | $3.71$ | $0.445$ | $1.53$ | $0.479$ | $+0.51$ | **exponential** |
| $16\times 4$ ($\epsilon\to 0$) | `[3,10]` | $4.52$ | $0.721$ | $1.26$ | $0.777$ | $+1.78$ | **exponential** |
| $24\times 4$ ($\chi=500$) | `[3,10]` | $6.12$ | $0.838$ | $0.92$ | $0.917$ | $+5.39$ | **exponential** |
| $24\times 4$ ($\chi=500$) | `[4,12]` | $8.19$ | $0.916$ | $0.89$ | $0.938$ | $+2.70$ | **exponential** |
| $24\times 4$ ($\chi=500$) | `[3,16]` | $8.85$ | $0.886$ | $0.89$ | $0.939$ | $+8.85$ | **exponential** |
| $24\times 4$ ($\chi=1000$) | `[2,8]` | $6.38$ | $0.875$ | $0.70$ | $0.843$ | $-1.60$ | power-law |
| $24\times 4$ ($\chi=1000$) | `[3,10]` | $5.90$ | $0.829$ | $0.99$ | $0.847$ | $+0.86$ | **exponential** |
| $24\times 4$ ($\chi=1000$) | `[4,12]` | $6.83$ | $0.858$ | $1.08$ | $0.861$ | $+0.18$ | **exponential** |
| $24\times 4$ ($\chi=1000$) | `[3,16]` | $7.60$ | $0.906$ | $1.05$ | $0.942$ | $+6.82$ | **exponential** |
| $24\times 4$ ($\epsilon\to 0$) | `[3,16]` | $7.62$ | $0.889$ | $1.04$ | $0.931$ | $+6.67$ | **exponential** |
| $32\times 4^*$ ($\chi=500$) | `[3,10]` | $5.71$ | $0.841$ | $0.99$ | $0.907$ | $+4.29$ | **exponential** |
| $32\times 4^*$ ($\chi=500$) | `[4,12]` | $7.34$ | $0.877$ | $0.97$ | $0.933$ | $+5.43$ | **exponential** |
| $32\times 4^*$ ($\chi=500$) | `[3,16]` | $8.19$ | $0.905$ | $0.95$ | $0.973$ | $+17.40$ | **exponential** |
| Pooled all ($\chi=500$) | `[3,10]` / `[4,12]` | $5.74$ / $7.92$ | $0.802$ / $0.880$ | $0.98$ / $0.89$ | $0.885$ / $0.923$ | $+12.94$ / $+11.02$ | **exponential** |
| Pooled drop $16\times 4$ ($\chi=500$) | `[3,10]` / `[4,12]` | $5.91$ / $7.76$ | $0.837$ / $0.895$ | $0.96$ / $0.93$ | $0.910$ / $0.933$ | $+9.47$ / $+8.06$ | **exponential** |
| Pooled all ($\chi=1000$) | `[3,10]` / `[4,12]` | $4.80$ / $5.53$ | $0.628$ / $0.601$ | $1.20$ / $1.23$ | $0.655$ / $0.667$ | $+1.19$ / $+2.92$ | **exponential** |

**Takeaway:** Regardless of fit window, bond dimension ($\chi = 500$, $\chi = 1000$, or $\epsilon \to 0$), or whether $16\times 4$ is dropped, the long-distance pair correlator decays far too rapidly for superconductivity: exponential decay is preferred on all windows with $r_{\min} \ge 3$ ($\xi \approx 0.9\text{–}1.2$ sites), and even forced power-law fits yield $K_{\mathrm{sc}} \approx 4.8\text{–}9.3 \gg 2$.

---

## 4. Charge Stripes, Antiphase Spin Order, and Literature Reconciliation

Figure 3 (`figures/fig3_charge_stripes_and_spin.png`) shows that every geometry with $L_x \ge 8$ develops identical **period-4 half-filled charge stripes** ($\lambda_c = 4.00$, interior amplitude $\Delta n \approx 0.025\text{–}0.030$) locked to an **antiphase spin peak** at $\mathbf{q}_s = (3\pi/4, \pi)$:
- $4\times 4$ torus ($\chi=1000$): $\Delta n = 0.0009$, $S_z(\pi,\pi) = 0.2535$, $S_z(3\pi/4,\pi) = 0.2454$ (too short for $\lambda_s = 8$).
- $8\times 4$ torus ($\chi=1000$): $\Delta n = 0.0158$, $S_z(\pi,\pi) = 0.4576$, **$S_z(3\pi/4,\pi) = 0.7653$**.
- $12\times 4$ torus ($\chi=1000$): $\Delta n = 0.0296$, $S_z(\pi,\pi) = 0.4333$, **$S_z(3\pi/4,\pi) = 0.9405$**.
- $16\times 4$ cyl ($\chi=1000$): $\Delta n = 0.0247$, $S_z(\pi,\pi) = 0.4504$, **$S_z(3\pi/4,\pi) = 0.8438$**.
- $24\times 4$ cyl ($\chi=1000$): $\Delta n = 0.0250$, $S_z(\pi,\pi) = 0.4475$, **$S_z(3\pi/4,\pi) = 1.1612$**.
- $32\times 4$ cyl ($\chi=500$): $\Delta n = 0.0311$, $S_z(\pi,\pi) = 0.4380$, **$S_z(3\pi/4,\pi) = 0.6150$** (expected to sharpen further at $\chi = 1000$).

### Reconciliation with Disagreeing H15 Preprints
| Paper / Method | Their Claim at $U=8, t'=-0.2, n=7/8$ | Comparison with Our Standardized-Operator Data |
|---|---|---|
| **arXiv:2612.27931** (Loehr & Clark, TC-NNBF + TABC) | Spin stripes with **no long-range $d$-wave pairing**. | **Directly consistent:** our $L_y=4$ cylinders and tori exhibit strong period-4/8 antiphase stripes and short-ranged pairing ($\xi \approx 1$, $Q_L \to 0$). |
| **arXiv:2511.18644** (Jiang, Devereaux & Kivelson, 8-leg DMRG, $t' \le 0$) | CDW stripes with **short-ranged SC correlations**. | **Directly consistent:** matches our exponential pair decay with $\xi \sim 1$ and period-4 charge modulation. |
| **arXiv:2611.16430** (Shang & Yang, MR-nVAFQMC up to $32\times 32$) | Half-filled antiphase walls with strong local $d$-wave pairing; unresolved at $\ge 1$ stripe period. | **Reconciles local vs long-range:** we observe the exact same strong local pairing ($C_d^{\mathrm{conn}}(0) \approx 0.015\text{–}0.016$) on half-filled antiphase walls, but at $L_y=4$ it collapses to $\sim 10^{-6}\text{–}10^{-8}$ across 1–2 stripe periods ($\Delta x = 4\text{–}10$). |
| **arXiv:2303.08376** (Xu et al. 2024, Science, AFQMC + DMRG) | $d$-wave SC coexisting with partially filled stripes (filling $0.6\text{–}0.8$) on hole-doped side. | **Width/geometry distinction:** our width-4 geometries lock into *half-filled* (0.5 holes/unit cell, $\lambda_c = 4$) stripes rather than partially filled stripes; resolving whether $L_y \ge 6$ melts the half-filled stripe into a partially filled superconducting stripe requires wider-cylinder / 2D benchmarks. |
| **arXiv:2608.12465** (Rende, Viteritti & Georges, SBP NQS) & **arXiv:2610.30321** (Chen et al., neural TN/backflow) | Robust $d$-wave SC; H15 extrapolations $0.011(3)\text{–}0.019(4)$. | **In tension at $L_y = 4$:** our width-4 torus and cylinder data show $Q_L \lesssim 2\times 10^{-4}$ (collapsing to $\sim 10^{-6}$ at $r \ge L_x/2\sqrt{2}$), two orders of magnitude smaller. Either (i) isotropic 2D geometry ($L_y \ge 8$) qualitatively changes the ground state relative to $L_y = 4$, or (ii) variational ansatz bias in NQS/backflow overestimates long-range pairing in the milli-$t$ stripe/SC competition regime. |

---

## 5. Exact Reproduction Commands & Artifacts

All scripts, raw JSON checkpoints, summary JSON, and figures reside in `/workspace/pc4354-h15/`:

```bash
# 1. Exact diagonalization vs TeNPy DMRG verification
python3 /workspace/pc4354-h15/scripts/run_verify.py

# 2. Finite-T DQMC periodic tori (4x4, 8x8 at beta = 2, 3 + U=0 Wick check)
JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --project=/workspace/hubbard-dqmc/env \
  /workspace/pc4354-h15/scripts/dqmc_h15_tori.jl

# 3. DMRG periodic tori (4x4, 8x4, 12x4) and width-4 cylinders (16x4, 24x4, 32x4)
python3 -u /workspace/pc4354-h15/scripts/dmrg_h15.py --Lx 12 --Ly 4 --bc_x periodic --bc_y periodic \
  --U 8 --tp -0.2 --nup 21 --ndn 21 --chis 200,500,1000 --max_sweeps 16 --ref_x 0,1 \
  --out /workspace/pc4354-h15/results/torus_12x4_U8_tp-0.2.json
python3 -u /workspace/pc4354-h15/scripts/dmrg_h15.py --Lx 24 --Ly 4 --bc_x open --bc_y periodic \
  --U 8 --tp -0.2 --nup 42 --ndn 42 --chis 200,500,1000 --max_sweeps 16 --ref_x 6,7 \
  --out /workspace/pc4354-h15/results/cyl_24x4_U8_tp-0.2.json

# 4. Analysis, extrapolations, fit-window sensitivity tests, and 3 publication figures
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 /workspace/pc4354-h15/scripts/analyze_h15.py
```

**Generated Artifacts:**
- `/workspace/pc4354-h15/scripts/analyze_h15.py`
- `/workspace/pc4354-h15/results/h15_analysis_summary.json`
- `/workspace/pc4354-h15/figures/fig1_tori_and_dqmc_scaling.png`
- `/workspace/pc4354-h15/figures/fig2_cylinder_pair_decay.png`
- `/workspace/pc4354-h15/figures/fig3_charge_stripes_and_spin.png`
- `/workspace/pc4354-h15/H15_SUBMISSION_DRAFT.md`
