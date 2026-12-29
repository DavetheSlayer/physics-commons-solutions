# Research Log: `PC-90860` (2D Random-Gaussian-Josephson Quantum Rotor Model)

- **Date:** 2026-12-25 (America/Chicago, UTC-6)
- **Workflow:** `rmpr4-alpha` (`4.0.0-alpha.5`, `manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`), project `/workspace/yang-mills/rmpr4/pc90860/`.

## Chronology of Work
1. **Initialization and Problem Intake:** Verified `rmpr4-alpha` default runtime (`4.0.0-alpha.5`), read the full `PC-90860` problem statement (`/workspace/yang-mills/rmpr4/pc-90860_problem.md`), and initialized/activated the RMPR project contract.
2. **Primary Literature Inspection:** Opened and inspected the arXiv pages for Dalidovich--Phillips (`cond-mat/0112151`, `cond-mat/0005119`), Granato (`2010.16072`), Phillips--Dalidovich (`cond-mat/0305373`), Tang--Chen (`0801.1466`), Kapitulnik--Kivelson--Spivak (`1712.07215`), and Ikeda (`cond-mat/0307563`), plus Scalapino--White--Zhang (1993) criteria.
3. **Spectral and Diamagnetic Derivations (Theorems 1--2):**
   - Derived the exact Kubo--Lehmann--Matsubara decomposition $\sigma_{L,\eta} = \Upsilon_L/\eta + \sigma^{\mathrm{auto}}_{L,\eta} = D_L/\eta + \sigma^{\mathrm{reg}}_{L,\eta}$, the exact $f$-sum rule, universal sandwich, and exact Matsubara identity at $\eta = 2\pi k T$ without analytic continuation.
   - Proved via the phase-modulus map $\psi \mapsto |\psi| \in \mathcal{H}_0$ and Cauchy--Schwarz on $\nabla\chi$ that $E_0(N=q) - E_0(N=0) \ge q^2/(2|V|)$ unconditionally for arbitrary frustrated real couplings $J \in \mathbb{R}^E$, and via the Schrödinger-semigroup diamagnetic inequality on $H_G - \mu N = H_G^{(\mu)} - \frac{1}{2}|V|\mu^2$ that $Z(\mu) \le e^{\beta|V|\mu^2/2} Z(0)$ and $\chi_G(J,T) = 1 - \frac{4\pi^2 T}{|V|}\mathbb{E}_{\mathrm{FK}}[W_{\mathrm{tot}}^2] \in [0,1]$.
   - Checked and rejected a naive charge-basis Dyson domination $Z_N(J)/Z_0(J) \le Z_N(|J|)/Z_0(|J|)$ because frustration lowers $Z_0(J)$ relative to $Z_0(|J|)$.
4. **Gaussian IBP, Gauge Periodicity, Nishimori Cone, and Percolation Griffiths Bound (Theorems 3--4):**
   - Derived the Stein/Gaussian IBP identity for $\mathbb{E}[\langle K\rangle_{L,T}]$, convexity positivity, and half-flux $(\pi/L)$-periodicity on $J_0 = 0$.
   - Proved the exact Quantum--Classical Nishimori Gauge Identity ($\beta_N = J_0/\Delta^2$) and self-contained Ginibre + SAW exponential decay of uniform phase order throughout $\mathcal{R}_{\mathrm{Nish}} = \{9J_0^2(J_0^2+\Delta^2) < \Delta^4\}$.
   - Used Theorem 2(1),(3) + dominated convergence to prove $\lim_{T\downarrow 0}\chi_{\mathrm{perc}}(T) = 0$ for subcritical bond percolation with arbitrary unbounded Gaussian couplings.
5. **Exact Pure-Rational 3-Site Frustrated Ring Discovery (Theorem 5):**
   - Discovered the exact zero-leakage $C_3$-invariant 3-state reduction of the 7-state ($N=0, |n_x|\le 1$) 3-site ring and its rational conic parameterization $J(t) = \frac{2(t+1)}{7-t^2}$, yielding exact $\mathbb{Q}$-certificates at $J=2$ (ferromagnetic, $|I_{0-}|^2=0, \Upsilon = 6/5$), $J=-10/9$ (frustrated negative stiffness $\Upsilon = -100/31$), and $J=-4$ (chiral level crossing $E_0=E_-=-3$, $D(0^+)=144/121, T(D-\Upsilon)\to 144/11$).
6. **Verification and Hygiene:** Built `verify_certificate.py` (pure `fractions.Fraction`, zero floats, zero `math`), verified `15/15` positive checks + `12/12` negative controls (`0.3483s`), verified `-O` exits with code `2`, removed `_scratch/` and `__pycache__/`, and audited all Markdown files.

## Revision 2 (2026-12-28, America/Chicago, UTC-6)
Hostile verification pass answering the maintainer review on issue #8096 (rmpr4-alpha 4.0.0-alpha.5, manifest daafd06f..., confirmed with `activate.py --runtime-info`; no new project initialised).
1. **Point 1 (Theorem 5 truncation):** reproduced the maintainer's numbers with a scratch floating-point cutoff study (`_revision/float_ring.py`): at $J=-4$ the converged $N=0$ levels are $-3.846494$, $-3.611898$ (non-degenerate) and $D = \Upsilon \approx -181.94$ at low $T$. Added exact checks `P18` (the 7-state space leaks under the rotor Hamiltonian) and `P19` (min-max certificate $E_0 < -3.846$). Theorem 5 is relabelled a truncated toy model throughout; its conclusions about the rotor model, including the $J=-4$ chiral level crossing, are withdrawn (Remark 5.1).
2. **Point 2 (scope):** replaced the claim that all five theorems are proved on the exact `PC-90860` Hamiltonian by a table of the model each result covers; Theorems 4 and 5 give no result for the full Gaussian model.
3. **Point 3 (C3 and Kubo sign):** withdrew the bound of the regular spectral weight by $\sqrt{J_0^2+\Delta^2}$ (it needs $\mathbb{E}[D_L] \ge 0$); restored the overall minus sign in the Kubo display of the proof of Theorem 1 (`P16`, `N15`). Also corrected (C2) from $\limsup$ to $\liminf$, which is what Theorem 1(4) gives.
4. Verifier: removed the `time` import and timing output; `19/19` positive checks and `16/16` negative controls pass; rerun byte-identical; `-O` exits 2. Overclaims ("unconditional", "directly on the exact Hamiltonian", "complete self-contained proofs") softened where claims changed.
