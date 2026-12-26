# PC-90857 Results Summary

**Problem:** Physics Commons `PC-90857` (Issue #7194) — *Can exponentially rare vortices change an asymptotically free theory? Prove or disprove that the two-dimensional RP³ (SO(3) rotor) model and the O(4) model have the same correlation length at low temperature.*

**Status:** Unconditional partial progress (5 unconditional theorems + 1 exact conditional reduction directly on the exact $O(4)$ and $\mathbb{RP}^3$ lattice measures on $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$, $L \ge 4$ even). The full low-temperature Task ($\lim_{\beta \to \infty} \limsup_{L \to \infty} |\xi^{\mathrm{RP}}_{\beta,L}/\xi^{\mathrm{O}}_{\beta,L} - 1| = 0$) remains open.

## Summary of Proved Theorems

| Result | Scope | Core Statement |
| :--- | :--- | :--- |
| **Theorem 1** | Unconditional ($\beta > 0$, even $L \ge 4$) | Exact $\mathbb{Z}_2$ gauge-field representation $Z^{\mathrm{RP}}_{\beta,L} = 2^{-2L^2}\sum_{\sigma} Z_{\beta,L}(\sigma)$ and $\langle \mathcal{O}\rangle^{\mathrm{RP}} = \sum_{\sigma} W_{\beta,L}(\sigma)\langle \mathcal{O}\rangle_{\beta,L;\sigma}$; exact cohomology $|\Sigma_{\mathrm{flat}}| = 2^{L^2+1}$ partitioned into $4$ holonomy classes of size $2^{L^2-1}$, with exact $O(4)$ identity on $\Sigma_{++}$. |
| **Theorem 2** | Unconditional ($\beta > 0$ / $\beta > 3/8$, even $L \ge 4$) | Exact diamagnetic bound $0 < Z_{\beta,L}(\sigma) \le Z^{\mathrm{O}}_{\beta,L}$ for all $\sigma \in \Sigma$ and $2^{-L^2-1} Z^{\mathrm{O}} \le Z^{\mathrm{RP}} \le Z^{\mathrm{O}}$; sharp geodesic frustration bound $\sum_{e \in \partial P} |S_x \cdot S_y| \le 2\sqrt{2}$; uniform-in-$L$ multi-vortex exponential suppression $\mu^{\mathrm{RP}}(\bigcap_{P \in B} A_P) \le (C_1 \beta^{3/2} e^{-(2-\sqrt{2})\beta})^{|B|}$ (and matching gauge-vortex bound), $C_1 = 3\pi(8e/3)^{3/2}$. |
| **Theorem 3** | Unconditional ($\beta > 0$, even $L \ge 4$) | Exact transfer-matrix spectral representation: $T^{\mathrm{O}}, T^{\mathrm{RP}} \ge 0$ compact, exact $\mathbb{Z}_2$ odd-sector annihilation by $T^{\mathrm{RP}}$, exact symmetrized Fourier kernel $\widetilde{S}_L(a,b;k_1) > 0$, strict positivity $F(0) > F(p) > 0$, $\xi^{\#}_{\beta,L} \in (0,\infty)$, and exact spectral formula for $(\xi^{\#}_{\beta,L})^2$ via $\frac{1}{4\sinh^2(m_{\alpha\gamma}/2)}$. |
| **Theorem 4** | Unconditional ($\beta > 0$, even $L \ge 6$) | Exact $SO(4)$ Gegenbauer $U_n$ character expansion with $c_n(\beta) = \frac{2(n+1)}{\beta} I_{n+1}(\beta)$, exact $\operatorname{Tr}(Q_x Q_y) = \frac{1}{4} U_2(S_x \cdot S_y)$, exact odd-harmonic extinction in $\mathbb{RP}^3$, exact tree/1D equivalence, and exact 2D high-temperature separation $(\xi^{\mathrm{O}}_{\beta,L})^2 - (\xi^{\mathrm{RP}}_{\beta,L})^2 = \frac{1}{48}\beta^4 + O(\beta^6)$ and $\xi^{\mathrm{RP}}_{\beta,L}/\xi^{\mathrm{O}}_{\beta,L} = 1 - \frac{1}{4}\beta^2 + O(\beta^4) < 1$. |
| **Theorem 5** | Unconditional ($\beta > 0$, simply-connected $B$) | Exact conditional Radon–Nikodym identity on the spin-vortex-free event $\mathcal{E}_{\mathrm{vf}}(B)$ with $R_B(\tilde S) = \prod_{e \in E(B)}(1 + e^{-2\beta \tilde S_x \cdot \tilde S_y})$, implying deterministic vortex freedom and exact equivalence for $|S_x \cdot S_y| \ge c > 1/\sqrt{2}$ constrained models. |
| **Theorem 6** | Exact Conditional Reduction | Exact identity $(\xi^{\mathrm{RP}}_{\beta,L}/\xi^{\mathrm{O}}_{\beta,L})^2 = (1 + \eta^{(2)}_{\beta,L})/(1 + \eta^{(0)}_{\beta,L})$, reducing the `PC-90857` Task to scale-$\xi$ control of $(\eta^{(2)} - \eta^{(0)})/(1 + \eta^{(0)})$ and isolating why $2 - \sqrt{2} < 2\pi$ leaves scale-$\xi$ $\mathbb{Z}_2$-vortex loops as the exact open obstruction. |

## Verification Verdict

- **Script:** `verify_certificate.py` (pure Python `int` and `fractions.Fraction`, zero floats, zero external dependencies, zero `math` imports).
- **Normal run (`python3 -I -B verify_certificate.py > check_output.txt`):** Exit code `0`; `15 positive checks passed, 12 negative controls passed (27 total) in 0.8956s.`; ends with `ALL_CHECKS_PASSED`.
- **`-O` guard run (`python3 -O -I -B verify_certificate.py`):** Exit code `2` (refuses to run with assertions disabled).
