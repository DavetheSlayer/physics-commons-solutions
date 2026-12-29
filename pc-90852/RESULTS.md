# PC-90852 Results Summary (Revision 3, 2026-12-28)

Revision 3 follows the second review on issue #8180. Theorem 5(2) is corrected: at $\Omega_H = \mu/m_{\max}$ a bound mode with $m = m_{\max}$ has $\operatorname{Re}\omega < \mu$ and is still superradiant, so $\chi_{m_{\max}}$ is only an upper bound on the stopping spin of a truncation; it is the stopping spin only in the idealisation $\omega = \mu$. A new result on an open part is **still not achieved**, and none is claimed.

Revision 2 follows review on issue #8180: the converse in Theorem 4(4) is corrected, Theorem 6 is withdrawn, known results are credited (problem statement #7057; Eperon–Ganchev–Santos, arXiv:1906.11257), and no new result on an open part is claimed (see `REVISIONS.md` and Remark 3.6 of `proof.md`).

| Result | Status | Scope & Key Content |
|---|---|---|
| **Theorem 1** | Proved | DEC/NEC identities, rational parametrization $x = 2M\Omega_H \in (-1,1)$, Christodoulou–Ruffini & Smarr laws, mass floor $M_f \ge M_{\mathrm{irr}} > M/\sqrt{2} > M/2$. The floor is the exact form of the "about $0.7M$" remark in #7057. |
| **Theorem 2** | Proved | Killing currents $(J^T, J^\Phi, J^K)$, horizon fluxes $\langle \mathcal{F}^T_{\mathcal{H}^+}\rangle = \frac{1}{2}\omega(\omega - m\Omega_H) I_0$, zero flux to $\mathcal{I}^+$ for $|\omega|<\mu$, axisymmetric stationary no-hair on Kerr, and the real-field $2\omega$-harmonic $|A_{2\omega}|^2 = \frac{1}{4}\mu^4|u|^4 > 0$ (the non-stationary stress tensor noted in #7057, written out). |
| **Theorem 3** | Proved (part 4 at the level of standard asymptotic estimates) | Separation and effective potential $V_{\mathrm{eff}}(r)$; threshold $m_{\mathrm{crit}} = \lfloor \mu/|\Omega_H|\rfloor + 1$ (the threshold $\ell_\star$ of arXiv:1906.11257); at $\omega = \mu$ a barrier ($V_{\mathrm{eff}}(3M) > \mu^2$, explicit for $m^2 > 20M^2\mu^2$) and a Coulombic well for all $(M,a,\mu)$ and large $m = \ell$; barrier integral $I_m = 2m\ln m + O(m)$. **Gives no mode and no growth rate**; the $e^{-4\ell\log\ell}$ rate is a formal result of arXiv:1906.11257, Eq. (6b). |
| **Theorem 4** | Proved | Closedness of $\mathcal{X}_{\mathrm{vac}}$, $\mathcal{X}_{\mathrm{axi}}$ and the axisymmetric Komar obstruction (remarks of #7057, proofs written out); linearized constraint decoupling at $D_{M,a}$; **corrected** Baire criterion: a disproof needs non-meagre failure in every neighbourhood of $D_{M,a}$ (sufficient: $D_{M,a} \in \overline{\operatorname{int}\mathcal{F}}$). The Revision-1 converse is withdrawn. |
| **Theorem 5** | Proved (algebra and an inversion lemma only) | Idealised ($\omega = \mu$) threshold spin $\chi_m = \frac{4M\mu m}{m^2+4M^2\mu^2}$; **corrected (Revision 3):** under the heuristic assumptions (A1)–(A2), the stopping spin of a finite-$m$ truncation lies in $[\chi(\omega_-/m_{\max}), \chi(\omega_+/m_{\max})]$, strictly below $\chi_{m_{\max}}$, which is only an upper bound; and an inversion lemma recovering $16\,M\mu\,\frac{\ln\ln(t_m/M)}{\ln(t_m/M)}$ from an assumed cascade. The heuristic, the truncation remark and the law are stated in #7057. |
| ~~Theorem 6~~ | **Withdrawn** | The "conditional reduction" assumed the Task in (H2) ($\Omega_H = 0$ means Schwarzschild) and Milestone 2 in Part 2. |
| New result on an open part (Task, Milestone 1 or 2) | **Not achieved** (Revisions 2 and 3) | Attempts reported in Remark 3.6 of `proof.md`; no claim made. |

## Verification Verdict
- Script: `verify_certificate.py` (exact `fractions.Fraction` arithmetic, no floats, no `math`/`time`/`random` imports, explicit `-O` guard).
- Command: `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt` (a rerun is byte-identical).
- Result: **20/20 positive checks**, **18/18 negative controls**, verdict `ALL_CHECKS_PASSED`.
- `-O` guard: `python3 -O verify_certificate.py` exits with code `2`.
