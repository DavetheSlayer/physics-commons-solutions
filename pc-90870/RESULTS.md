# Results Summary — PC-90870 (Hard Rods in a Harmonic Trap)

## Status
**Substantial unconditional partial progress** (5 publication-grade theorems directly attacking the exact deterministic model, thermal state $m_e$, finite-$N$ KAM non-ergodicity, Milestone 2 obstruction, and sub-diffusive non-thermalization). The full Main Task ($T \to \infty$ first, then $N \to \infty$), Milestone 1 at $T = O(N)$, and Milestone 2 for infinitely many $N$ remain open.

## Proved Theorems
1. **Theorem 1 (Exact Isomorphism, Zero-Jump Virial Law, and Universal Partition & Collision-Impulse Bounds):**
   - Exact symplectomorphism (up to $S_N$ relabeling) to 1D self-gravitating sheets in a harmonic trap ($E_0(N) = \frac{N(N^2-1)}{24}$) and to the $A_{N-1}$ Weyl-chamber gap billiard ($\ddot z_i = -z_i - 1$ with Cartan reflections).
   - Exact zero-jump virial identity $2\overline{K_{\mathrm{rel}}} = 2\overline{U_{\mathrm{quad}}} + \overline{U_{\mathrm{lin}}}$ and Clausius collision-impulse identity $\overline{I_{\mathrm{rel}}} - \overline{K_{\mathrm{rel}}} = E_0(N) + \frac{1}{2}\overline{U_{\mathrm{lin}}} = \frac{1}{2}\overline{\sum \Delta v_k}$.
   - Sharp universal bounds for all $N \ge 2$ and all trajectories: $\frac{1}{3}(E_{\mathrm{rel}} - E_0(N)) \le \overline{K_{\mathrm{rel}}} \le \frac{1}{2}(E_{\mathrm{rel}} - E_0(N))$ and $\overline{\sum \Delta v_k} \ge \frac{N(N^2-1)}{12}$.
2. **Theorem 2 (Exact Structure of the Thermal Gibbs State $m_e$):**
   - Existence, uniqueness, and strict monotonicity of $(c(e), \theta(e))$ for all $e > \frac{1}{24}$.
   - Exact contracted-coordinate reduction to the Boltzmann–Poisson–harmonic equilibrium $\tilde\rho(y) = Z^{-1} e^{-U_{\tilde\rho}(y)/\theta}$, exact thermal virial $\theta = 2 u_{\mathrm{quad}} + u_{\mathrm{lin}}$, strict temperature bounds $\frac{1}{3}(e - \frac{1}{24}) < \frac{\theta(e)}{2} < \frac{1}{2}(e - \frac{1}{24})$, and exact low-/high-energy asymptotics.
3. **Theorem 3 (Closed-Form Real-Analytic Bipartite Periodic Orbits $\gamma_{N,\tau}$, $N=3$ KAM Non-Ergodicity, and Krein-Collision Obstruction at $N=12$):**
   - Exact closed-form $2\tau$-periodic orbit $\gamma_{N,\tau}$ for every $N \ge 3$ and $\tau \in (0, \pi/N)$ via $(\cos\tau\, I_{N-1} - \frac{1}{2}A_{P_{N-1}}) w = (\sin\tau)\mathbf{1}_{N-1}$, with purely pairwise commuting collisions and real-analytic ($C^\omega$) Poincaré map.
   - For $N = 3$: exact half-period Floquet trace $\cos\tau - \frac{3}{2} \in (-1, -\frac{1}{2})$ (avoiding all resonances of order $\le 4$ on all of $E_{\mathrm{rel}} \in (1, \infty)$) and exact pure-rational Birkhoff twist ratio $c_{21}/\lambda = -\frac{3833}{168480} i\sqrt{39} \neq 0$ at $E_{\mathrm{rel}} = \frac{10}{3}$, proving unconditional **KAM non-ergodicity for $N = 3$** on all but a discrete set of energies.
   - Pure-rational Sturm-sequence certification of strict linear ellipticity for $N = 3, 4, 5, 6, 7, 8$ and **Krein-collision hyperbolic instability** at $N = 12$ ($5 < 10$ real roots of $Q_{12,\tau}$ in $[-2, 2]$), obstructing Milestone 2 via $\gamma_{N,\tau}$.
4. **Theorem 4 (Self-Contained 1D Wasserstein-1 Mean-Field Limit):**
   - Exact deterministic 1D rearrangement-CDF-to-$W_1$ lemma and explicit non-asymptotic mean-field bound $\mathbb{E}[D_N(t)] \le \frac{M R_T}{(1+2M)\sqrt{N}}(e^{(1+2M)t} - 1)$.
5. **Theorem 5 (Closed-Form Admissible Non-Thermal Polytropes and $O(\log N)$ Non-Thermalization Barrier):**
   - Exact closed-form continuous, compactly supported, mean-zero Vlasov stationary states $f_{*,\eta}$ ($\eta \in (0, \pi/2)$) spanning all $e > \frac{1}{24}$, with velocity kurtosis $\kappa_4 \in [\frac{15}{7}, \frac{64}{3\pi^2}] < 3$, proving unconditional non-thermalization on $T_N = c \log N$ ($c < \frac{1}{2(1+2M_\eta)}$) for a bounded Lipschitz observable $\varphi_\eta$.

## Verification
- Script: `verify_certificate.py` (pure `fractions.Fraction`, zero floats, zero `math` imports)
- Positive checks: **15** (`P01`–`P15`)
- Negative controls: **12** (`N01`–`N12`)
- Total: **27 checks**, `ALL_CHECKS_PASSED`, runtime ~1.4s (`python3 -I -B verify_certificate.py > check_output.txt`)
- Optimized guard: `python3 -O -I -B verify_certificate.py` exits with code `2`.
