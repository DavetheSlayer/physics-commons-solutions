# PC-90903 Executive Summary of Proved Results

**Problem:** Physics Commons **PC-90903** (#7942) — *Charge gap $\Delta_c$ of the undoped three-band CuO$_2$ Emery-Hubbard model at parameter sets P1, P2, P3*.  
**Outcome:** **Partial progress** — 5 unconditional exact theorems + 1 Exact Conditional Reduction Theorem, certified in pure rational arithmetic (`18/18` positive certificates, `12/12` adversarial negative controls, `0` floats). The thermodynamic-limit values of $\Delta_c(\mathrm{P1}), \Delta_c(\mathrm{P2}), \Delta_c(\mathrm{P3})$ to $0.10\text{ eV}$ and compatibility with $2.0 \pm 0.1\text{ eV}$ remain **OPEN**.

---

## Summary Table of Certified Exact Values (in eV, except $J$ in meV)

| Quantity | P1 | P2 | P3 | Certificate |
|---|---:|---:|---:|---|
| $U_d$ / $\Delta$ (exact inputs) | $6.5429$ / $6.0019$ | $6.5429$ / $7.1079$ | $9.4000$ / $6.5480$ | `P01` |
| Atomic gap $\Delta_c^{\mathrm{at}} = \min(\Delta, U_d)$ | $6.0019$ (CT) | $6.5429$ (**MH**) | $6.5480$ (CT) | `P07` |
| $B_{1g}$ ligand energy $\varepsilon_L = \Delta - 2t_{pp} + t'_{pp}$ | $4.8199$ ($< U_d$) | $5.9259$ ($< U_d$, **crossover**) | $5.3660$ ($< U_d$) | `P07`, `P08` |
| Non-interacting Band 1 $[\varepsilon_1(M), 0]$ | $[-2.372276, 0]$ | $[-2.488723, 0]$ | $[-2.638377, 0]$ | `P02` |
| Non-interacting Band 2 $[\Delta - 2t'_{pp}, \varepsilon_2(M)]$ | $[5.7499, 6.010176]$ | $[6.8559, 7.232623]$ | $[6.2960, 6.822377]$ | `P03`, `P04` |
| Non-interacting Band 3 $[\Delta - 2t'_{pp}, \Lambda]$ ($W_3 = \frac{78}{25}$) | $[5.7499, 8.8699]$ | $[6.8559, 9.9759]$ | $[6.2960, 9.4160]$ | `P05`, `P06` |
| Plaquette $E_0^{\mathrm{plaq}}(1)$ | $-1.186821$ | $-1.253574$ | $-1.341735$ | `P09` |
| Plaquette Zhang-Rice singlet $E_{\mathrm{ZR}}$ | $0.752994$ | $1.011374$ | $1.256169$ | `P10` |
| Plaquette 1st excited state $E_0(1) + \varepsilon_{E_u}$ ($< \varepsilon_L$) | $4.689079$ | $5.728326$ | $5.080265$ | `P11` |
| **Plaquette charge gap $\Delta_c^{\mathrm{plaq}}$** | **$3.126636$** | **$3.518521$** | **$3.939638$** | `P12` |
| Plaquette gap diff vs P1 | $0$ | $+0.391885$ | $+0.813002$ | `P12` |
| 4th-order superexchange $J^{(4)}$ (meV) | $112.671$ | $117.649$ | $122.371$ | `P14` |
| **Exact $\mathrm{Cu}_2\mathrm{O}$ $J_{\mathrm{Cu}_2\mathrm{O}} = E_T - E_S$ (meV)** | **$94.250$** | **$100.324$** | **$100.907$** | `P13`, `P14` |
| Anderson lower bound on $e_0(1)$ (all $L \ge 2$) | $\ge -2.0061$ | $\ge -2.0951$ | $\ge -2.1685$ | `P15`, `P16` |
| FM variational upper bound on $e_0(1)$ (all $U_d \ge 0$, even $L \ge 4$) | $\le -1.0347$ | $\le -1.1059$ | $\le -1.1684$ | `P17` |

---

## Key Mathematical Highlights

1. **All Six Global Bloch Band Edges Proved Analytically (Theorem 1):** Exact real-symmetric gauge equivalence $\tilde{h}(\mathbf{k}) = U(\mathbf{k})^\dagger h(\mathbf{k}) U(\mathbf{k})$, Schur-complement PSD proofs for Bands 1 and 3, exact determinant factorization $P_{\mathbf{k}}(\Delta - 2t'_{pp}) = 16 s_x^2 s_y^2 (t_{pp} + t'_{pp})[2t_{pd}^2 - (\Delta - 2t'_{pp})(t_{pp} - t'_{pp})]$ for Band 2 minimum, and a bilinear-convexity Sylvester-inertia proof for Band 2 maximum.
2. **Oxygen-Hopping ZSA Crossover for P2 (Theorem 2):** In the atomic limit, P2 actually lies on the Mott-Hubbard side ($U_d = 6.5429 < \Delta = 7.1079$); oxygen hopping shifts $\varepsilon_L = \Delta - 2t_{pp} + t'_{pp} = 5.9259 < U_d$, moving P2 across the ZSA boundary into the charge-transfer regime.
3. **Exact 5-Orbital $\mathrm{CuO}_4$ Plaquette Reduction & Non-Bonding First Excited State (Theorem 3):** Exact $C_{4v}$ decoupling reduces the 5-orbital interacting plaquette to a 2-orbital $(d, L)$ Hubbard dimer plus 3 free-fermion ligand modes. Because $U_p = 0$, the first excited state above the Zhang-Rice singlet in $N_h = 2$ is the $E_u$ non-bonding excitation ($E_0(1) + \varepsilon_{E_u}$), lying below the $(d, L)$ triplet $\varepsilon_L$, yet still $3.82$–$4.72\text{ eV}$ above $E_{\mathrm{ZR}}$. The exact plaquette charge gaps obey $\Delta_c^{\mathrm{plaq}}(\mathrm{P1}) < \Delta_c^{\mathrm{plaq}}(\mathrm{P2}) < \Delta_c^{\mathrm{plaq}}(\mathrm{P3})$.
4. **Algebraic Explanation of Magnon-Scale Degeneracy (Theorem 4):** Exact Fock-space reduction of the $\mathrm{Cu}_2\mathrm{O}$ trimer to $Q_2$ and $Q_4$ yields $J^{(4)} = \frac{4t_{pd}^4}{\Delta^2}(\frac{1}{U_d} + \frac{1}{\Delta})$ directly from the characteristic polynomials and shows that non-perturbative $J_{\mathrm{Cu}_2\mathrm{O}}$ agrees to $< 0.67\%$ between P2 and P3 (and $< 7.1\%$ across all three sets).
5. **Thermodynamic-Limit Energy Brackets (Theorem 5) & Conditional Reduction (Theorem 6):** Exact zero-overlap plaquette-sum decomposition $H = \sum_{\mathbf{r}} H_{\mathrm{cell}}(\mathbf{r})$ yields rigorous Anderson lower bounds, paired with $U_d$-independent ferromagnetic Slater-determinant upper bounds valid for all even $L \ge 4$ and all $U_d \ge 0$. Theorem 6 isolates the exact remaining many-body error-budget and finite-size-scaling obligations needed to settle PC-90903.
