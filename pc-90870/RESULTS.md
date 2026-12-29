# Results Summary — PC-90870 (Hard Rods in a Harmonic Trap)

## Status
**Partial progress** (five theorems on the exact deterministic model, the thermal state $m_e$, finite-$N$ KAM non-ergodicity for $N=3$, single-angle stability certificates for the bipartite orbits, and sub-diffusive non-thermalization). Revision 2 (2026-12-28) corrects Theorem 2 and limits Theorem 3(4) to the certified angles; see `REVISIONS.md`. The full Main Task ($T \to \infty$ first, then $N \to \infty$), Milestone 1 at $T = O(N)$, and Milestone 2 for infinitely many $N$ remain open.

## Proved Theorems
1. **Theorem 1 (Exact Isomorphism, Zero-Jump Virial Law, and Universal Partition & Collision-Impulse Bounds):**
   - Exact symplectomorphism (up to $S_N$ relabeling) to 1D self-gravitating sheets in a harmonic trap ($E_0(N) = \frac{N(N^2-1)}{24}$) and to the $A_{N-1}$ Weyl-chamber gap billiard ($\ddot z_i = -z_i - 1$ with Cartan reflections).
   - Exact zero-jump virial identity $2\overline{K_{\mathrm{rel}}} = 2\overline{U_{\mathrm{quad}}} + \overline{U_{\mathrm{lin}}}$ and Clausius collision-impulse identity $\overline{I_{\mathrm{rel}}} - \overline{K_{\mathrm{rel}}} = E_0(N) + \frac{1}{2}\overline{U_{\mathrm{lin}}} = \frac{1}{2}\overline{\sum \Delta v_k}$.
   - Sharp universal bounds for all $N \ge 2$ and all trajectories: $\frac{1}{3}(E_{\mathrm{rel}} - E_0(N)) \le \overline{K_{\mathrm{rel}}} \le \frac{1}{2}(E_{\mathrm{rel}} - E_0(N))$ and $\overline{\sum \Delta v_k} \ge \frac{N(N^2-1)}{12}$.
2. **Theorem 2 (Exact Structure of the Thermal Gibbs State $m_e$):**
   - Existence, uniqueness, and strict monotonicity of $(c(e), \theta(e))$ for all $e > \frac{1}{24}$, via strict displacement convexity of the contracted free energy (Revision 2; the earlier linear-convexity argument was invalid).
   - Exact contracted-coordinate reduction to the Boltzmann–Poisson–harmonic equilibrium $\tilde\rho(y) = Z^{-1} e^{-U_{\tilde\rho}(y)/\theta}$, exact thermal virial $\theta = 2 u_{\mathrm{quad}} + u_{\mathrm{lin}}$ with $u_{\mathrm{lin}} = \frac{1}{4}\iint|y-y'|\tilde\rho\tilde\rho$ (Revision 2: prefactor $\frac{1}{4}$), strict temperature bounds $\frac{1}{3}(e - \frac{1}{24}) < \frac{\theta(e)}{2} < \frac{1}{2}(e - \frac{1}{24})$, and leading-order asymptotics $\theta(e) = \frac{2}{3}(e - \frac{1}{24}) + O((e - \frac{1}{24})^2)$ and $\theta(e) = e - \frac{1}{4}\sqrt{e/\pi} + O(1)$ (Revision 2; previously $e - \sqrt{e/\pi}$).
3. **Theorem 3 (Closed-Form Real-Analytic Bipartite Periodic Orbits $\gamma_{N,\tau}$, $N=3$ KAM Non-Ergodicity, and Sturm Certificates at Selected Angles):**
   - Exact closed-form $2\tau$-periodic orbit $\gamma_{N,\tau}$ for every $N \ge 3$ and $\tau \in (0, \pi/N)$ via $(\cos\tau\, I_{N-1} - \frac{1}{2}A_{P_{N-1}}) w = (\sin\tau)\mathbf{1}_{N-1}$, with purely pairwise commuting collisions and real-analytic ($C^\omega$) Poincaré map; $E_{\mathrm{rel}}/N^3$ ranges over $(\frac{1}{24}(1 - \frac{1}{N^2}), \infty)$ (Revision 2; previously stated as $(\frac{1}{24}, \infty)$).
   - For $N = 3$: exact half-period Floquet trace $\cos\tau - \frac{3}{2} \in (-1, -\frac{1}{2})$ (avoiding all resonances of order $\le 4$ on all of $E_{\mathrm{rel}} \in (1, \infty)$) and exact pure-rational Birkhoff twist ratio $c_{21}/\lambda = -\frac{3833}{168480} i\sqrt{39} \neq 0$ at $E_{\mathrm{rel}} = \frac{10}{3}$, proving **KAM non-ergodicity for $N = 3$** on all but a discrete set of energies.
   - Pure-rational Sturm certificates at single angles: strict linear ellipticity for $N = 3, 4$ at $(\frac{4}{5}, \frac{3}{5})$, $N = 5, 6, 7$ at $(\frac{12}{13}, \frac{5}{13})$, $N = 8$ at $(\frac{24}{25}, \frac{7}{25})$, and linear instability of $\gamma_{12,\tau}$ at $(\frac{40}{41}, \frac{9}{41})$ ($5 < 10$ real roots of $Q_{12,\tau}$ in $[-2, 2]$). Other angles, and other $N \ge 12$, are numerical evidence only; this does not obstruct Milestone 2 via $\gamma_{N,\tau}$ (Revision 2).
4. **Theorem 4 (Self-Contained 1D Wasserstein-1 Mean-Field Limit):**
   - Exact deterministic 1D rearrangement-CDF-to-$W_1$ lemma and explicit non-asymptotic mean-field bound $\mathbb{E}[D_N(t)] \le \frac{M R_T}{(1+2M)\sqrt{N}}(e^{(1+2M)t} - 1)$.
5. **Theorem 5 (Closed-Form Admissible Non-Thermal Polytropes and $O(\log N)$ Non-Thermalization Barrier):**
   - Exact closed-form continuous, compactly supported, mean-zero Vlasov stationary states $f_{*,\eta}$ ($\eta \in (0, \pi/2)$) spanning all $e > \frac{1}{24}$, with velocity kurtosis $\kappa_4 \in [\frac{15}{7}, \frac{64}{3\pi^2}] < 3$, proving unconditional non-thermalization on $T_N = c \log N$ ($c < \frac{1}{2(1+2M_\eta)}$) for a bounded Lipschitz observable $\varphi_\eta$.

## Verification
- Script: `verify_certificate.py` (pure `fractions.Fraction`, zero floats, zero `math` imports)
- Positive checks: **20** (`P01`–`P20`)
- Negative controls: **18** (`N01`–`N18`)
- Total: **38 checks**, `ALL_CHECKS_PASSED` (`GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt`, byte-identical on rerun, no timing output)
- Optimized guard: `python3 -O verify_certificate.py` exits with code `2`.
- Revision record: `REVISIONS.md`.
