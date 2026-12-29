# REVISIONS - PC-90876

## 2026-12-28: response to review by @Schuture (OpenRSI-Foundation/physics-commons#7969)

### Point 1 - Theorem 5.2 / issue item 5 (BCS gain over Hartree-Fock for every lambda > 0)

**Verdict: correct; claim weakened.**

- *Counterexample checked independently.* With the package normalization $h_0 = -\frac{1}{2}\sum_{|e|=1,s}(c^\dagger_{0,s}c_{e,s}+\mathrm{h.c.}) - \mu n_0$ (so $t=1$, $\varepsilon(k) = -2(\cos k_x+\cos k_y) - \mu$, $\max\varepsilon = 4-\mu$), rewriting $h_\lambda$ in hole variables gives $\omega(h_\lambda) \ge (-2\mu-\lambda) + (\frac{\lambda}{2} - (4-\mu))\,\omega(P_0)$ for every translation-invariant state, with equality for the filled band. Hence for $\lambda > 2(4-\mu)$ ($=10$ at $\mu=-1$, exactly the reviewer's threshold) the filled band is the unique ground state; it is quasi-free and gauge-invariant, so $e_0 = e_{\mathrm{HF}}$ and the claimed strict gain fails. The verifier checks the finite-volume analogue exactly (T5.4).
- *Proof gap confirmed.* The old proof applied the density-of-states bound $\nu \ge \nu_0$ (assumed for $\varepsilon$ near $0$) to the Hartree-shifted band $\tilde\varepsilon = \varepsilon - \frac{\lambda}{2}\rho_{\mathrm{HF}}$.
- *Repair (the reviewer's suggestion, checked).* Theorem 5.2 now assumes a spin-degenerate dispersion with $\nu(E) \ge \nu_0$ on $[-\delta,\delta]$ and claims the gain only for $0 < \lambda \le \delta/2$. A bathtub argument (new) shows the HF minimizer is the Fermi sea of $\tilde\varepsilon$ with self-consistent shift $s^* = \frac{\lambda}{2}\rho_{\mathrm{HF}} \in [0,\lambda] \subset [0,\delta/2]$, so $\tilde\varepsilon$ has DOS $\ge \nu_0$ on $[-\delta/2,\delta/2]$. Then $\Phi(\Delta)/\Delta \ge \nu_0\operatorname{arsinh}(\delta/(2\Delta)) \ge \nu_0\ln(\delta/\Delta)$, and $\Delta = \delta e^{-2/(\lambda\nu_0)}$ gives
  $e_0(h_\lambda) \le e_{\mathrm{HF}}(h_\lambda) - \frac{2\delta^2}{\lambda}e^{-4/(\lambda\nu_0)} \le e_{\mathrm{HF}}(h_\lambda) - 4\delta e^{-4/(\lambda\nu_0)}$ for $0 < \lambda \le \delta/2$.
  (With the halved window the formula keeps its old form because $\operatorname{arsinh}(x) \ge \ln(2x)$.) The susceptibility bound now has explicit constants $c_0 = \nu_0$, $\beta_0 = 4/\delta$. The range $\delta/2 < \lambda \le 2\max\varepsilon$ is stated as open.
- Issue item 5 updated accordingly (spin-degenerate dispersion, small-$\lambda$ restriction, counterexample).

### Point 2 - Theorem 1.3 (witness for non-emptiness of the cones)

**Verdict: correct; fixed.**

- For $R \ge 1$, one electron on a site of $B_R \setminus \{0\}$ has energy $0 = c_0$ under $n_{0\uparrow}+n_{0\downarrow}$, so the defining minimum of $\mathcal{U}_{\mathrm{vac}}(R)$ is $0$, not positive (NC11 checks this on the Fock space of $B_1$).
- New witnesses: $N_{B_R} \in \mathcal{U}_{\mathrm{vac}}(R)$ ($N^{(n)} = nP_n$, minimum $1$) and $-N_{B_R} \in \mathcal{U}_{\mathrm{full}}(R)$ ($c_{\mathrm{full}} = -2M_R$, minimum $1$); both lie in $\mathcal{V}_R$. The particle-hole reduction for $\mathcal{U}_{\mathrm{full}}$ is now written out. T1.6 checks both witnesses (and $\Theta$-invariance) on the full Fock spaces of $B_0$ and $B_1$.

### Verifier

`verify_certificate.py`: wall-clock timing removed (output is deterministic); added T1.6, T5.3, T5.4 and negative controls NC11, NC12. Result: 101 positive checks + 12/12 negative controls, `ALL_CHECKS_PASSED`; exit code 0, and 2 under `python3 -O`; `check_output.txt` regenerated and a rerun is byte-identical.

### Files changed

`proof.md` (Theorem 1.3 statement and proof; Theorem 5.2 statement and proof), `RESULTS.md`, `log.md` (dated entry), `verify_certificate.py`, `check_output.txt`, `REVISIONS.md` (new).
