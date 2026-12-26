# PC-90903 RMPR 4.0.0-alpha.5 Research & Hostile Self-Audit Log

## 1. Startup Receipt & Contract Binding
- **Workflow / Runtime:** `rmpr4-alpha` executing immutable release `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).
- **Project Root:** `/workspace/yang-mills/rmpr4/pc90903/`.
- **Source Policy:** `literature_enabled` (owner standing defaults). Primary model verification performed directly against `gap.py` in the proposer's pinned repository (`wjw12/openrsi-emery-charge-gap`, commit `f071284889bc5f9b3ec6b89955d8d312ddda680a`), plus primary metadata verification of Zaanen-Sawatzky-Allen (1985), Emery (1987), Zhang-Rice (1988), Thio et al. (1990), Coldea et al. (2001), Kung et al. (2016), Vitali et al. (2019), Cui et al. (2020), Biborski et al. (2020), and Reaney et al. (2025).
- **Frozen Target:** Undoped three-band CuO$_2$ Emery-Hubbard model in hole language ($U_p = V_{pd} = 0$) at exact rational parameter sets P1, P2, P3 from Issue #7942. Main target ($\Delta_c$ to $0.10\text{ eV}$ in the thermodynamic limit and compatibility with $2.0 \pm 0.1\text{ eV}$) kept strictly distinct from scoped partial-progress theorems.

## 2. Derivation Milestones & Key Pivots
1. **Model-Convention Verification:** Checked `one_body` in `gap.py` line by line. Confirmed that $t'_{pp} = 0.126\text{ eV}$ is an **across-Cu** oxygen-oxygen hopping ($p_x(x,y) \leftrightarrow p_x(x+1,y)$ and $p_y(x,y) \leftrightarrow p_y(x,y+1)$ with amplitude $-t'_{pp}$). This enters the single-$\mathrm{CuO}_4$-plaquette $B_{1g}$ ligand energy as $+t'_{pp}$ (giving $\varepsilon_L = \Delta - 2t_{pp} + t'_{pp}$), NOT $-t'_{pp}$ or $0$.
2. **Complete Analytical 3-Band Bloch Extrema (Theorem 1):**
   - Constructed exact gauge unitary $U(\mathbf{k}) = \mathrm{diag}(1, i e^{ik_x/2}, i e^{ik_y/2})$ mapping $h(\mathbf{k})$ to real symmetric $\tilde{h}(\mathbf{k})$.
   - Proved Band-1 minimum and Band-3 maximum globally via exact $2 \times 2$ Schur-complement PSD inequalities.
   - Discovered exact determinant factorization $P_{\mathbf{k}}(\Delta - 2t'_{pp}) = 16 s_x^2 s_y^2 (t_{pp}+t'_{pp})[2t_{pd}^2 - (\Delta - 2t'_{pp})(t_{pp}-t'_{pp})]$ proving Band-2 global minimum.
   - **Pivot on Band-2 global maximum:** An initial fixed-subspace Courant-Fischer trial vector $e_+ = (0,1,1)^T/\sqrt{2}$ failed at $X = (\pi, 0)$ (where Band 2 and Band 3 swap character across the $X \to M$ avoided crossing). Pivoted to Sylvester's law of inertia on $\Lambda_2 I - \tilde{h}(\mathbf{k})$, reducing $\varepsilon_2(\mathbf{k}) \le \varepsilon_2(M)$ to the bilinear determinant $\det T(u, v) \le 0$ on $[A/B, 1]^2$, proved in 4 corner evaluations.
3. **ZSA Crossover & Single-Plaquette $N_h = 2$ Spectrum (Theorems 2-3):**
   - Identified that P2 sits on the Mott-Hubbard side of the bare atomic boundary ($U_d = 6.5429 < \Delta = 7.1079$) and crosses into the charge-transfer regime ($\varepsilon_L = 5.9259 < U_d$) only through oxygen hopping $t_{pp}, t'_{pp}$.
   - Proved exact $C_{4v}$ decoupling of the 5-orbital interacting plaquette into a 2-orbital $(d, L)$ Hubbard dimer plus 3 free-fermion ligand modes. Discovered that because $U_p = 0$, the first excited state above $E_{\mathrm{ZR}}$ in $N_h = 2$ is the non-bonding $E_u$ excitation $E_0(1) + \varepsilon_{E_u}$, strictly below the $(d, L)$ triplet $\varepsilon_L$.
4. **$mathrm{Cu}_2mathrm{O}$ Superexchange & Sign-Check Catch (Theorem 4):**
   - Verified the $2 \times 2$ triplet ($Q_2$) and $4 \times 4$ singlet ($Q_4$) invariant subspaces directly against the full $3 \times 3$ ($S_z = 1$) and $9 \times 9$ ($S_z = 0$) Fock-space matrices.
   - **Hostile self-audit catch during verifier run 1:** In `P14`, the initial sign for the $O(t_{pd}^4)$ coefficient of $E_T$ was written as $-4/\Delta^3$ instead of $+4/\Delta^3$. The exact rational verifier caught this immediately (`AssertionError` on `a1*a1 - D*a2 == 0`). Corrected to $E_T = -2t_{pd}^2/\Delta + 4t_{pd}^4/\Delta^3 + O(t_{pd}^6)$ and $E_S = -2t_{pd}^2/\Delta - 4t_{pd}^4/(U_d \Delta^2) + O(t_{pd}^6)$, making the physical origin of both channels ($+4/\Delta^3$ triplet Pauli blocking and $-4/(U_d\Delta^2)$ singlet $d^2$ virtuality) transparent.
5. **Thermodynamic-Limit Bounds & Conditional Reduction (Theorems 5-6):**
   - Verified entrywise on $L=2$ and $L=4$ tori that $H = \sum_{\mathbf{r}} H_{\mathrm{cell}}(\mathbf{r})$ holds with zero overlap error when oxygen on-site energy is halved to $\Delta/2$.
   - Constructed the $U_d$-independent ferromagnetic Slater-determinant upper bound with pointwise-certified rational trial parameter $c \le 4t_{pd}/(\Delta + 2t'_{pp})$.
   - Confirmed honestly that intensive energy-per-site bounds cannot certify the $O(1)$ charge gap $\Delta_c$, isolating the exact remaining many-body error-budget and finite-size-scaling obligations in Theorem 6.

## 3. Final Hostile Audit Checklist
- **Statement fidelity:** Exact match to PC-90903 (#7942) and `gap.py`; no silent assumption of $U_p > 0$ or $t'_{pp} = 0$.
- **Zero false closure:** Main target and Partial Credits #1-#4 explicitly marked **OPEN**.
- **Pure-rational verification:** `python3 -I -B verify_certificate.py` passes **18/18** positive certificates and **12/12** adversarial negative controls with zero floating-point arithmetic in any check; `python3 -I -B -O verify_certificate.py` exits with code `2`.
- **Clean deliverables:** Scratch scripts and RMPR runtime state removed after logging, leaving exactly the 6 required files in `/workspace/yang-mills/rmpr4/pc90903/`.
