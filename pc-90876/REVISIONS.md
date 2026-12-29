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

## Revision 3 (2026-12-28): response to the second review by @Schuture (OpenRSI-Foundation/physics-commons#7969)

### Point 1 - Theorem 3.3 / issue item 3 (Kohn-Luttinger d-wave negativity off the Fermi surface)

**Verdict: correct; claim withdrawn (weakened).**

- *Checked independently.* For $L \in \{4,6\}$ all levels $\varepsilon(k) = -2(\cos k_x+\cos k_y)$ are integers, and $\mu \in \{-1/2,-3/2\}$, so $\min_k|\varepsilon(k)-\mu| = 1/2$ on every grid used (T3.4): no momentum in any of the sums lies on $\varepsilon(k)=\mu$, and every shell $S_e$ used has $|e-\mu| \ge 1/2$. The negative numbers therefore say nothing about the second-order Kohn-Luttinger kernel on the Fermi surface.
- *Why no Fermi-surface repair.* A Fermi-surface statement needs the kernel on the actual curve $\varepsilon(k)=\mu$ (continuum integral or grid limit), a definition of the $T=0$ susceptibility when levels sit at $\mu$ (on a grid the finite-$T$ term of a degenerate pair is $\beta/4$ and diverges, T3.5), and a proof of the sign. We do not have such a proof, so we take the reviewer's second option.
- *Change.* Theorem 3.3 is renamed "Off-Fermi-surface finite-grid $d_{x^2-y^2}$ sums"; its statement, proof, the theorem heading, the scope note, `RESULTS.md`, issue item 3 and the verifier wording now describe the numbers only as finite-grid sums with $\min|\varepsilon-\mu| = 1/2$. The "exact rational certification of second-order Kohn-Luttinger negativity" and any Milestone 2 reading are withdrawn. NC13 rejects the superseded reading. The values themselves are unchanged (the statement now also lists the $L=6$, $\mu=-3/2$ values already asserted by the verifier).

### Point 2 - Theorem 4.3 / issue item 4 (Milestone 1 FFLO separation witness)

**Verdict: correct; claim withdrawn (weakened).**

- $\bar\omega_{\mathrm{FFLO}}$ was constructed as a translation average of pure quasi-free states; nothing in the package shows it is a ground state (unique or otherwise) of any $h \in \mathcal{V}'_R$, and we cannot exhibit such a Hamiltonian. It is a proper mixture of the distinct states $\omega_\theta$ (NC14).
- *Change.* Theorem 4.3 is now "FFLO example state with a finite-momentum condensate and $\mathcal{J}>0$": the state, $C_Q = 1/16$ and $\mathcal{J} = 1/(2\pi^2)$ are unchanged, but the sentence "This rigorously confirms why Milestone 1 ... must include the explicit no-condensate condition" and the "separation witness" label are removed from `proof.md`, `RESULTS.md`, issue item 4 and the verifier. Whether some $h \in \mathcal{V}'_R$ has a unique ground state with $C_Q > 0$ and $\mathcal{J} > 0$ is listed as open.

### Verifier (Revision 3)

Added T3.4, T3.5, NC13, NC14; relabelled T3.3 and T4.3. Result: 105 positive checks + 14/14 negative controls, `ALL_CHECKS_PASSED`; exit code 0, and 2 under `python3 -O`; `check_output.txt` regenerated and a rerun is byte-identical.

### Files changed (Revision 3)

`proof.md` (scope note; Theorem 3 heading, intro, item 3 and proof Part 3; Theorem 4 heading and item 3; open problems), `RESULTS.md`, `log.md` (dated entry), `verify_certificate.py`, `check_output.txt`, `REVISIONS.md` (this section).
