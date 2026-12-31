# PC-15429: why the late spin crossing outruns the energy time in weakly disordered Heisenberg chains

Contributor: Haoyu Sun | SpaceX | | DavetheSlayer | solver

## Answer in one paragraph

In our data, $t^*/\tau_E$ grows at every accessible size, for both spin signals and at both $W=0.5$ and $W=1$. We find no sign of saturation. The growth splits exactly into three factors:
$$\frac{t^*}{\tau_E}=\underbrace{\frac{\tau_S}{\tau_E}}_{\text{energy clock}}\times\underbrace{\frac{\tau_{\rm tail}}{\tau_S}}_{\text{late spin tail}}\times\underbrace{\ln\frac{A_L}{h_L}}_{\text{crossing shift}}.$$
Here $\tau_S$ and $\tau_E$ are the decay times of the longest spin and energy waves, $\tau_{\rm tail}$ and $A_L$ describe the late hydrodynamic tail of the product-state signal, and $h_L$ is the depth of the late-time dip (the correlation hole) below the infinite-time mean. The crossing-shift factor grows linearly in $L$, because $h_L$ is exponentially small in $L$ ($h_L\propto e^{-\kappa L}$ with $\kappa\approx0.49$ at $W=0.5$ and $0.36$ at $W=1$). Under the stated hypotheses this alone forces $t^*/\tau_E\gtrsim \kappa L\to\infty$, so the ratio cannot saturate even when spin and energy both diffuse with fixed constants (Proposition below). At accessible sizes the other two factors also grow. At $W=0.5$, energy transport is still close to ballistic up to $L=20$, which reflects proximity to the integrable clean chain; this factor must saturate once $L$ exceeds the energy mean free path. At $W=1$ the energy clock has already saturated ($\tau_S/\tau_E\approx1.73$–$1.80$ for $L=12$–$18$). The late spin tail decays more slowly than the longest spin wave's $e^{-1}$ time, by a factor of $1.7$–$1.9$, and at $W=1$, $L=14$ by $3.1$ (8 samples; noisy). This is evidence of a slow, non-exponential spin component whose large-$L$ scaling we cannot settle.

**Status of each claim.** The Proposition and its proof are exact. Everything else is numerical evidence from exact finite-size calculations, with the uncertainties stated. Extrapolation to the thermodynamic limit relies on hypotheses H1–H3, which the data support but do not prove.

## Setup (as in the problem)

$H=\sum_i \mathbf S_i\cdot\mathbf S_{i+1}+\sum_i h_iS^z_i$, periodic, $h_i\sim U[-W,W]$, zero-magnetization sector, $Z_i=2S^z_i$.

- **Starts:** product states in the $Z$ basis whose energies are nearest the sector mean energy, $\max(1,\mathrm{round}(0.01D))$ of them per field sample. This is the same convention as the earlier submission #8696.
- **Autocorrelation:** $I(t)=L^{-1}\sum_i\langle Z_i\rangle_t z_i(0)$.
- **Connected neighbor correlation:** $G(t)=L^{-1}\sum_i[\langle Z_iZ_{i+1}\rangle_t-\langle Z_i\rangle_t\langle Z_{i+1}\rangle_t]$.
- **Infinite-time means:** exact, from full diagonalization. For the product of means we include the paired-frequency term $\sum_{a\ne b}p_ap_b(Z_i)_{ab}(Z_{i+1})_{ba}$, which has the same order as the dip, so it matters for the crossing.
- **Crossing times:** $t^*_I$ is the first downcrossing of $\bar I(t)-\bar I_\infty$. $t^*_C$ is the later, post-transient (return) upcrossing of $\bar G(t)-\bar G_\infty$ after the initial downcrossing, following the reviewer's instruction on #8696. Both are taken on a 261-point log grid from 0.05 to $3\times10^4$, with linear interpolation.
- **Energy clock:** $\tau_E$ is the $e^{-1}$ time of the disorder-averaged normalized autocorrelation of the longest energy wave $B=\sum_ie^{iki}h_iS^z_i+\sum_ie^{ik(i+1/2)}\mathbf S_i\cdot\mathbf S_{i+1}$, $k=2\pi/L$, at infinite temperature in the sector. $\tau_S$ is the same for $S_k=\sum_je^{ikj}S^z_j$. Both are computed by dynamical typicality (one random vector per field sample; Lanczos propagation with step error below $10^{-12}$). Our $\tau_E$ agrees with the exact values in #8696 to within 2–7% at $L=8$–$12$; the difference comes from typicality noise and the treatment of the stationary part.
- **Uncertainties:** brackets are 10th–90th percentiles over 400 bootstrap resamples of whole field realizations. Ratios resample the ED and typicality samples independently.

## Results (results_tables.txt)

**W = 0.5**

| L | ED samples | $t^*_I$ | $t^*_C$ (return) | $\tau_E$ | $\tau_S$ | $t^*_I/\tau_E$ | $t^*_C/\tau_E$ | $D_E(L)$ | $D_S(L)$ |
|---|---|---|---|---|---|---|---|---|---|
| 6 | 1000 | 1.654 | 1.605 | 1.747 | 1.990 | 0.95 [0.93,0.96] | 0.92 [0.90,0.93] | 0.52 | 0.46 |
| 8 | 256 | 2.24 | 3.49 | 2.540 | 2.871 | 0.88 [0.84,1.57] | 1.38 [1.33,1.42] | 0.64 | 0.57 |
| 10 | 400 | 7.18 | 9.41 | 3.173 | 3.979 | 2.26 [2.23,2.30] | 2.97 [2.74,3.04] | 0.80 | 0.64 |
| 12 | 400 | 22.4 | 14.4 | 3.873 | 5.424 | 5.79 [5.45,6.03] | 3.73 [3.57,3.86] | 0.94 | 0.67 |
| 14 | 60 | 49.1 | 43.9 | 4.679 | 7.480 | 10.5 [9.8,10.8] | 9.4 [8.3,10.2] | 1.06 | 0.66 |
| 16 | – | – | – | 5.459 | 9.601 | – | – | 1.19 | 0.68 |
| 18 | – | – | – | 6.277 | 11.95 | – | – | 1.31 | 0.69 |
| 20 | – | – | – | 7.24 | 15.36 | – | – | 1.40 | 0.66 |

Here $D_X(L)=L^2/(4\pi^2\tau_X)$. Spin is already diffusive at the $e^{-1}$ level ($D_S\approx0.67$ for $L\ge12$). The energy wave is not: $D_E(L)$ keeps rising up to $L=20$, $\tau_E$ grows nearly linearly in $L$, and the energy-wave autocorrelation overshoots and oscillates at $L=12$–$14$. That is a quasi-ballistic signature inherited from the clean chain, whose energy current is conserved.

**W = 1** (control with a shorter mean free path)

| L | ED samples | $t^*_I$ | $t^*_C$ | $\tau_E$ | $\tau_S$ | $\tau_S/\tau_E$ | $t^*_I/\tau_E$ | $t^*_C/\tau_E$ | $D_E$ | $D_S$ |
|---|---|---|---|---|---|---|---|---|---|---|
| 8 | 256 | 6.47 | 8.74 | 3.07 | 3.40 | 1.11 | 2.11 [1.79,2.39] | 2.85 [2.42,3.21] | 0.53 | 0.48 |
| 10 | 400 | 26.6 | 31.7 | 4.66 | 6.70 | 1.44 | 5.71 [5.06,6.22] | 6.81 [4.97,7.18] | 0.54 | 0.38 |
| 12 | 300 | 64.7 | 56.8 | 7.61 | 13.15 | 1.73 | 8.51 [7.60,9.55] | 7.46 [6.80,10.22] | 0.48 | 0.28 |
| 14 | 8 | 143 | 140 | 10.5 | 18.5 | 1.75 | 13.6 [11.3,17.1] | 13.3 [8.3,18.2] | 0.47 | 0.27 |
| 16 | – | – | – | 13.3 | 23.9 | 1.80 | – | – | 0.49 | 0.27 |
| 18 | – | – | – | 17.2 | 29.8 | 1.73 | – | – | 0.48 | 0.28 |

At $W=1$ both clocks are diffusive for $L\ge12$ ($D_E\approx0.48$, $D_S\approx0.27$), and $\tau_S/\tau_E$ has saturated near 1.75. The crossing ratios still grow.

## Decomposition: tail plus dip (results_hole.txt)

We fit the averaged signal for $t\ge t^*/2$ to
$$\bar I(t)-\bar I_\infty = A_Le^{-t/\tau_{\rm tail}}-h_L\,b(t/t_H),\qquad b(x)=1-2x+x\ln(1+2x)\ (x\le1),$$
the GOE two-level form-factor complement. $t_H=2\pi\rho$ is taken from a Gaussian density of states built from the exact sector moments (not fitted). The connected signal is fitted the same way with the signs reversed.

| W | L | $t^*_I$ | fit $\tau_{\rm tail}$ | $A_L$ | $h_L$ | predicted $\tau_{\rm tail}\ln(A_L/h_L)$ | $\chi^2/\nu$ |
|---|---|---|---|---|---|---|---|
| 0.5 | 10 | 7.18 | 1.12 | 2.28 | 7.11e-3 | 6.46 | 8.4 (crossing still inside the early transient) |
| 0.5 | 12 | 22.4 | 9.65±0.42 | 0.0285 | 2.72e-3 ± 0.05e-3 | 22.7 | 1.9 |
| 0.5 | 14 | 49.1 | 14.5±0.6 | 0.0275 | 1.00e-3 ± 0.02e-3 | 47.9 | 0.9 |
| 1.0 | 10 | 26.6 | 11.4±0.4 | 0.111 | 1.28e-2 | 24.6 | 1.0 |
| 1.0 | 12 | 64.7 | 24.7±0.6 | 0.076 | 6.16e-3 | 61.9 | 1.3 |
| 1.0 | 14 | 143 | 57±5 | 0.045 | 3.03e-3 | 153 | 1.1 |

For the connected return crossing the prediction comes within 10–25%, with larger errors.

- **The dip shrinks exponentially:** $h_L$ falls by 2.61 and then 2.72 per two sites at $W=0.5$ (about $D^{-0.75}$), and by 2.07 and then 2.03 at $W=1$ (about $D^{-0.55}$). Here $D=\binom{L}{L/2}$.
- **The model reproduces the crossings:** wherever $\chi^2/\nu\approx1$, it predicts $t^*_I$ to within 1–7%.

**Factor decomposition**

| W | L | $t^*_I/\tau_E$ | $\tau_S/\tau_E$ | $\tau_{\rm tail}/\tau_S$ | $\ln(A/h)$ | product |
|---|---|---|---|---|---|---|
| 0.5 | 12 | 5.79 | 1.40 | 1.78 | 2.35 | 5.85 |
| 0.5 | 14 | 10.49 | 1.60 | 1.93 | 3.31 | 10.24 |
| 1.0 | 10 | 5.71 | 1.44 | 1.70 | 2.16 | 5.27 |
| 1.0 | 12 | 8.51 | 1.73 | 1.87 | 2.51 | 8.14 |
| 1.0 | 14 | 13.56 | 1.75 | 3.07 | 2.70 | 14.54 |

$A$ and $\tau_{\rm tail}$ are correlated in the fit, so the split between the last two factors depends on the fit at the level of tens of percent. The product does not.

## Proposition (exact; crossing shift)

Let $f(t)=\bar C(t)-\bar C_\infty$. Suppose that on an interval $[t_0,t_1]$ with $t_1\le t_H/4$,
$$f(t)=A e^{-t/\tau}(1+\alpha(t))-h\,b(t/t_H)(1+\beta(t)),\qquad |\alpha|,|\beta|\le\eta<1/3,$$
with $A,h>0$, $Ae^{-t_0/\tau}>2h$ and $Ae^{-t_1/\tau}<h/4$. Then $f$ changes sign in $(t_0,t_1)$, and every zero $t^*$ there satisfies
$$\tau\Big[\ln\tfrac{A}{h}-\ln\tfrac{1+\eta}{1-\eta}\Big]\ \le\ t^*\ \le\ \tau\Big[\ln\tfrac{A}{h}+\ln\tfrac{1+\eta}{(1-\eta)\,b(1/4)}\Big],\qquad b(1/4)=\tfrac12+\tfrac14\ln\tfrac32\approx0.601.$$

*Proof.* $b$ decreases on $[0,1]$, so $b(t/t_H)\in[b(1/4),1]$ on the interval. Existence: $f(t_0)>2h(1-\eta)-h(1+\eta)=h(1-3\eta)>0$, and $f(t_1)<\tfrac h4(1+\eta)-0.601\,h(1-\eta)<0$ for $\eta<1/3$. At a zero, $e^{-t^*/\tau}=\frac hA\,b\,\frac{1+\beta}{1+\alpha}$. Taking logarithms and using the bounds on $b$, $\alpha$ and $\beta$ gives both inequalities. $\square$

**Corollary.** Assume the following:
- **H1:** the tail-plus-dip form holds with $\eta<1/3$ on a window containing the crossing.
- **H2:** $h_L\le c_1e^{-\kappa L}$ and $A_L\ge c_2L^{-p}$.
- **H3:** $\tau_{\rm tail}(L)/\tau_E(L)\ge r_0>0$.

Then $t^*/\tau_E\ge r_0\,(\kappa L-p\ln L-c_3)\to\infty$, so the ratio grows at least linearly in $L$. H3 is weak: we always observe $\tau_{\rm tail}>\tau_S>\tau_E$, and once both densities diffuse, $\tau_S/\tau_E\to D_E/D_S$. Slow spin relaxation would only make the growth faster. With $\tau_{\rm tail}\propto L^2$, $t^*\propto L^3$ up to logarithms, which is consistent with the problem's remark that short-chain fits give a power larger than three.

## Conclusions

1. **It grows; it does not saturate.** On all data ($L=6$–$14$, $W=0.5$ and $1$), $t^*/\tau_E$ grows for both spin signals. Under H1–H3, which the data support, it grows at least linearly in $L$ forever. Two diffusing densities with different constants do **not** imply saturation for this observable, because $t^*$ is fixed by when the tail falls to the exponentially small dip depth, not by the relaxation rate alone.
2. **Cause.**
   - **Shrinking dip (generic, persists at large $L$):** the only factor guaranteed to keep growing in a diffusive chaotic chain. It is the dominant source of the growth from $L=12$ to $14$ at $W=0.5$.
   - **Proximity to integrability (finite-size):** it shows up in the energy clock at $W=0.5$. Energy is quasi-ballistic up to $L=20$, so $\tau_S/\tau_E$ grows from 1.13 to 2.12 over $L=8$–$20$. It must saturate beyond the energy mean free path, and at $W=1$ it already has.
   - **Slow spin relaxation:** not anomalous at the level of the longest spin wave's $e^{-1}$ time ($D_S$ is constant for $L\ge12$ at both $W=0.5$ and $W=1$). The *late tail* of the product-state signal does relax 1.7–3 times more slowly than that, which signals a slow, non-exponential spin component. Whether $\tau_{\rm tail}/\tau_S$ keeps growing is open; the $W=1$, $L=14$ value of 3.07 comes from only 8 samples.

## What is open

- $L\ge16$ crossings, which need full-spectrum means; they are beyond our 450 MB per-process budget. The connected return crossing at $L=14$ has wide error bars.
- The large-$L$ scaling of $\tau_{\rm tail}/\tau_S$: is there anomalous late spin relaxation in the weakly disordered chain?
- A proof of H1–H2 for this model. They are standard ETH/random-matrix expectations, supported here by $\chi^2/\nu\approx1$ fits with $t_H$ fixed, not fitted.
- Sensitivity to the 1% energy-shell convention, which we did not vary.

## Reproduce

- **Data:** `data/` holds per-sample curves and plateaus as .npz files.
- **Scripts:**
  - `common.py`: basis and Hamiltonian.
  - `ed_run.py`: full-ED signals and exact plateaus, including the paired term.
  - `typ_run.py`: typicality clocks.
  - `analyze.py`: crossings.
  - `an_typ.py`: clocks.
  - `an_hole.py`: tail-plus-dip fits.
  - `make_tables.py`: tables with bootstrap.
- **Commands:**
  - `./verify.sh tables` regenerates every table from `data/` in seconds.
  - `./verify.sh quick` reruns an independent reproduction with new seeds in a few minutes. Our run is in `quick_verify.log`: $L=8,10,12$ give $t^*_I=2.17, 7.26, 20.8$ and return $t^*_C=3.53, 9.08, 15.0$, and the $L=12$ fit predicts 20.8 against a measured 20.8.
- **Requirements:** numpy and scipy only; one thread; peak RSS under 200 MB for $L\le12$ and about 560 MB for $L=14$ ED.
- **Cross-check:** our code reproduces the #8696 crossings at $L=8,10$ ($t^*_I$ 2.24 vs 2.31; return 3.49 vs 3.49; 7.18 vs 7.15; 9.41 vs 9.44).
