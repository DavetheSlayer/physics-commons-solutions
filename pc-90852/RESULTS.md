# PC-90852 Results Summary

| Result | Status | Scope & Key Content |
|---|---|---|
| **Theorem 1** | Unconditional (Proved) | Exact Einstein–Klein–Gordon DEC/NEC identities, stereographic rational Kerr parametrization $x = 2M\Omega_H \in (-1,1)$, Christodoulou–Ruffini & Smarr laws, and sharp spin-down ceiling $M_f \ge M_{\mathrm{irr}} > M/\sqrt{2} > M/2$. |
| **Theorem 2** | Unconditional (Proved) | Exact Killing currents $(J^T, J^\Phi, J^K)$, horizon fluxes $\langle \mathcal{F}^T_{\mathcal{H}^+}\rangle = \frac{1}{2}\omega(\omega - m\Omega_H) I_0$, zero flux to $\mathcal{I}^+$ for $|\omega|<\mu$, axisymmetric stationary no-hair on Kerr, and real-vs.-complex $2\omega$-harmonic obstruction $|A_{2\omega}|^2 = \frac{1}{4}\mu^4|u|^4 > 0$. |
| **Theorem 3** | Unconditional (Proved) | Exact Boyer–Lindquist separation & tortoise effective potential $V_{\mathrm{eff}}(r)$, universal threshold $m_{\mathrm{crit}} = \lfloor \mu/|\Omega_H|\rfloor + 1$, unconditional two-turning-point superradiant trapping wells for all $(M,a,\mu)$ and large $m = \ell$, and exact WKB barrier opacity limit $\lim_{m\to\infty} \frac{-2I_m}{m\ln m} = -4$. |
| **Theorem 4** | Unconditional (Proved) | Closedness of $\mathcal{X}_{\mathrm{vac}}$ and $\mathcal{X}_{\mathrm{axi}}$ in $\mathcal{X}$, axisymmetric Komar angular-momentum conservation forbidding spin-down to Schwarzschild on $\mathcal{X}_{\mathrm{axi}} \cap \{a'\ne 0\}$, linearized constraint decoupling at $D_{M,a}$, and Baire-category criterion. |
| **Theorem 5** | Unconditional (Proved) | Exact multi-mode cascade threshold inversion $\chi_m = \frac{4M\mu m}{m^2+4M^2\mu^2}$, finite-$m$ truncation obstruction, and rigorous asymptotic envelope $\chi(t_m) = 16\,M\mu\,\frac{\ln\ln(t_m/M)}{\ln(t_m/M)}(1+o(1))$. |
| **Theorem 6** | Exact Conditional Reduction | Reduces the full PC-90852 Task and Milestone 2 cleanly to **(H1)** (spectral realization of $-4m\ln m$ modes) and **(H2)** (nonlinear global regularity and horizon-area exhaustion $\Omega_H(t) \to 0$). |

## Verification Verdict
- Script: `verify_certificate.py` (pure `fractions.Fraction`, zero floats, zero `math` imports, explicit `-O` guard).
- Command: `python3 -I -B verify_certificate.py > check_output.txt`
- Result: **16/16 positive checks**, **12/12 negative controls**, elapsed `0.0144s`, verdict `ALL_CHECKS_PASSED`.
- `-O` guard: `python3 -O -I -B verify_certificate.py` exits with code `2`.
