# PC-90858 Partial Result Summary: Spectral, Reflection-Positivity, Virial, Strong-Coupling, and Free-Field Theorems for 3D Noncompact Staggered Lattice $\mathrm{QED}_3$

## Overview

This package establishes five self-contained theorems (proofs corrected in Revisions 2 and 3 after review) advancing Physics Commons problem **PC-90858** (issue `#7195`: *Do massless electrons in two space dimensions acquire mass from their own gauge field?*), working directly with the exact staggered Dirac operator $D_\theta$, noncompact Gaussian gauge measure on $(\ker d_1)^\perp$, and uniform holonomy average $h \in [0, 2\pi)^3$.

## Summary of Proved Theorems (see `proof.md`)

1. **Theorem 1 (Spectral Invariants, Plaquette-Moment Identity & Envelopes):**
   - Exact gauge-independent second moment $\operatorname{Tr}(-D_\theta^2) = \frac{3}{2}V$ and sharp operator-norm bound $\|D_\theta\|_{\mathrm{op}} \le 3$ (vs. $\|D_0\|_{\mathrm{op}} \le \sqrt{3}$).
   - Exact fourth-moment Wilson-plaquette identity: for all even $L \ge 6$, $\operatorname{Tr}((-D_\theta^2)^2) = \frac{33}{8}V - \frac{1}{2}\sum_{x,\mu<\nu}\cos\Theta_{\mu\nu}(x)$ (with exact Polyakov-loop correction $+\frac{1}{8}\sum_{x,\mu}\cos\Phi_\mu(x)$ at $L = 4$).
   - Universal deterministic condensate envelopes $\frac{m}{m^2+3/2} \le \Sigma_{N,L}(\beta,m) \le \frac{1}{m}$ and exact linear $O(m)$ vanishing $\lim_{m\to 0^+}\Sigma_{N,L}(\beta,m) = 0$ at fixed $(L, \beta)$ for all real $N \ge 1$.
2. **Theorem 2 (Link-Reflection Positivity & 3D Staggered Lieb Flux-Phase Maximum):**
   - Exact forest gauge-fixing of both cuts (with $\mathrm{cut}_1 = 0$ for $4 \mid L$ and $\mathrm{cut}_1 = \pi$ for $L \equiv 2 \pmod 4$) yields $\tilde B = -\varepsilon_+ B = \frac{1}{2}P_{\partial\Lambda_+} \ge 0$ and the exact exterior-power Cauchy–Schwarz reflection inequality $\det(m+D_\theta) \le \sqrt{\det(m+D_{\theta_+})\det(m+D_{\theta_-})}$.
   - Iterating across all link-bisecting hyperplanes in all three directions yields the sharp global determinant maximum $\det(m+D_\theta) \le \det(m+D_{\pi/L})$ for all $\theta \in \mathbb{R}^{3V}$ (with $\det(m+D_{\pi/4}) = (m^2 + 3/2)^{32}$ at $L = 4$) and the thermodynamic free-energy upper bound $\limsup_{L\to\infty}\frac{1}{V}\log(Z_{N,L}/Z_{0,L}) \le N f_{\mathrm{free}}(m)$.
3. **Theorem 3 (Discrete Hodge Decomposition, Virial Schwinger–Dyson Identity & Convexity):**
   - Exact orthogonal decomposition $C^1 = \operatorname{im}(d_0) \oplus H^1 \oplus (\ker d_1)^\perp$ with $\dim(\ker d_1)^\perp = 2(V-1)$ and $\lambda_{\max}(d_1^* d_1) = 12$.
   - Exact noncompact Gaussian dilation / Virial Schwinger–Dyson identity $\beta\langle S_G(\theta^\perp)\rangle = (V-1) + \frac{N}{2}\langle\operatorname{Tr}((m+D_\theta)^{-1}\mathcal{J}_\theta)\rangle$, exact thermodynamic cross-covariances, and joint convexity of $f_{N,L}(\beta,m)$ in $(\beta, N)$.
4. **Theorem 4 (Strong-Coupling Exponential Convergence to the Monomer–Dimer Gas):**
   - Sharp closed-loop transverse norm bound $\|P_{(\ker d_1)^\perp} n\|_2^2 \ge 15/4$ ($L = 4$) and $\ge 4$ ($L \ge 6$ even), yielding exact exponential character decay $\le e^{-c_L/\beta}$ ($c_4 = 5/32$, $c_L = 1/6$ for $L \ge 6$).
   - Rigorous proof of the strong-coupling monomer–dimer translation in `PC-90858`: $|Z_{1,L}(\beta,m)/Z_{0,L}(\beta) - P_{\mathrm{MD},L}(m)| \le (m+3)^V e^{-c_L/\beta}$ and $\lim_{\beta\to 0^+}\Sigma_{1,L}(\beta,m) = \frac{1}{V}P'_{\mathrm{MD},L}(m)/P_{\mathrm{MD},L}(m)$.
5. **Theorem 5 (Free-Field Holonomy Tiling, Watson-Integral Asymptotics & Weak-Coupling Limit):**
   - Exact quenched free-field holonomy-tiling identity $\Sigma_{0,L}(\infty, m) = \Sigma_{\mathrm{free}}(m)$ with zero finite-volume error for every even $L \ge 4$.
   - Exact small-mass expansion $\Sigma_{\mathrm{free}}(m) = \frac{2}{3}I_{\mathrm{SC}} m - \frac{2}{\pi}m^2 + O(m^3)$ and rigorous $\beta \to \infty$ convergence at fixed $(L, m)$, contrasting with the non-commuting continuum limit of the Task.

## Verification Certificate

`verify_certificate.py` (pure Python 3 stdlib, exact `fractions.Fraction` and $\mathbb{Q}(i)$ arithmetic, refuses `-O` with exit code `2`):
- **127 exact positive checks + 14/14 negative controls (`NC1`–`NC14`) passed** (`ALL_CHECKS_PASSED`; deterministic output, no timing).
- Verbatim output saved in `check_output.txt`.

## Open Caveats Preserved

- The main Task of **PC-90858** ($\lim_{\beta\to\infty}\beta^2\Sigma_1^+(\beta) = 0$ or its disproof) and **Milestones 1–3** (uniform $\beta^{-2}$ scaling bound at $N=1$, large-$N$ vanishing, and quenched $N=0$ breaking) remain open.
- No truncation of Dyson–Schwinger equations, unrigorous $1/N$ expansion, or assumption of conformal invariance is used anywhere.

## Revision 2 (answering maintainer review on physics-commons #7961)

- Theorem 3(3): the covariance identity is $\partial_\beta\Sigma_{N,L} = -\operatorname{Cov}(V^{-1}\operatorname{Tr}(m+D_\theta)^{-1}, S_G)$ for every $N \ge 0$; the factor $N$ on the left was an error (correct only at $N = 1$).
- Theorem 4(1): the exact Gaussian value holds only for chains with zero winding flux $\Phi(n)$; for $\Phi(n) \neq 0$ (including the straight $L = 4$ winding loop) the expectation is $0$. The bound $e^{-c_L/\beta}$ and part (2) are unchanged; a remark notes that flux-zero characters decay at rate $1/6$ for every even $L \ge 4$.
- Theorem 5(2): $I_{\mathrm{SC}} = \frac{\sqrt{6}}{32\pi^3}\Gamma(\tfrac{1}{24})\Gamma(\tfrac{5}{24})\Gamma(\tfrac{7}{24})\Gamma(\tfrac{11}{24}) \approx 1.516386$ (prefactor corrected from $\sqrt{6}/(96\pi^3)$, which gives $W_{\mathrm{SC}} = I_{\mathrm{SC}}/3 \approx 0.505462$); both values are now certified by rational interval arithmetic in the verifier.
- See `REVISIONS.md` for details.

## Revision 3 (answering the second maintainer review on physics-commons #7961)

- Theorem 2(2), proof: the two reflection cuts together are crossed by $4L^2$ plaquettes, not $2L^2$. The counting step now reads $K(\theta^*_\pm) = 2k_\pm + 4L^2$ and $k_{\mathrm{cut}} \le 4L^2 - 1$, which gives the strict inequality $K(\theta^*_+) + K(\theta^*_-) > 2K(\theta^*)$. The statement of Theorem 2 is unchanged. The verifier checks the plaquette classes and the counting identity exactly on $L = 4, 6$ (Suite 2.5), and NC14 records that the superseded count fails.
- See `REVISIONS.md` for details.
