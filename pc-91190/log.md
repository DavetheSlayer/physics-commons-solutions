# RMPR4 Research Log - PC-91190

**Runtime:** `rmpr4-alpha` (`4.0.0-alpha.5`, manifest `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).  
**Target:** PC-91190 (*Can two ideal dipole kicks orient a quantum rotor more strongly than the best classical pair?* - prove or disprove $Q = C$).

## Chronological Research & Audit Trail

1. **Problem & Source Intake:**
   - Read `/workspace/yang-mills/rmpr4/pc-91190_problem.md` and opened all four arXiv references (`physics/0505060v2`, `1205.2510v1`, `quant-ph/0310099`, `1502.00019`) plus the proposer's pinned GitHub repository (`DelicateNorman/two-kick-rotor-limit@1ad670f7`).
   - Verified our discrete Legendre-transform evaluator against the proposer's benchmark $(25, 249, 0.1074, 0.0056) \mapsto 0.970366269060 > 0.97036$.

2. **Two-Direction Search for Counterexamples ($Q > C$ vs $Q = C$):**
   - **Global FFT sweep:** Exploiting the exact Fourier polynomial structure of $t \mapsto F_Q(A, B, s, t)$ (coefficients $2 Z_{j,j+1} \overline{c_j} c_{j+1}$), scanned ~4.9M parameter points across $A \in [0.5, 25]$, $B \in [-25, 40]$, $s \in [0.05, \pi]$, and 1024 values of $t \in [0, 2\pi)$ simultaneously. Top non-semiclassical hit: $(1, 25, 1.745, 0.0552) \mapsto 0.96574 < C$.
   - **Fractional-revival scan:** Scanned neighborhoods of $s = p\pi/q$ ($q \le 6$) with $A, |B| \le 60$ and FFT over all $t \in [0, 2\pi)$. Maximum observed: $0.95916$ near $s \approx \pi/6$, strictly below $C$.
   - **Hybrid quantum-classical limit ($A, s$ fixed, $B \to \infty, Bt = c$):** Evaluated $I(A, s, c) = \frac{1}{2}\int_0^\pi \sin\theta |(U_s K_A 1)(\theta)|^2 \cos(\theta - c\sin\theta)\, d\theta$. Optimization converged to the classical diagonal slice $C_{\mathrm{diag}} = \sup_{a, c} C(a, a, c) \approx 0.971865 < C$ (and a local quantum maximum $0.966525$ at $A \approx 0.992, s \approx 1.726, c \approx 1.380$).
   - **Semiclassical $O(h^2)$ probe at $(a^*, b^*, c^*)$:** Found $(a^*, b^*, c^*) \approx (2.806535, 2.886247, 1.397727)$, $C^* \approx 0.97266306581275$. Evaluating $F_Q$ along $h = t \in \{0.02, 0.01, 0.005, 0.003, 0.002\}$ gave $(F_Q - C^*)/h^2 \to -203.8 < 0$, indicating strictly sub-classical approach from below.
   - **Verdict of counterexample search:** No counterexample $F_Q > C$ found in any regime; pivoted to proving unconditional structural, spectral, boundary, revival, and small-impulse theorems toward $Q = C$.

3. **Breakthrough - Exact One-Kick Identity (Theorem 1):**
   - Numerical 1-kick semiclassical probe gave $(Q_1(b_1^*/h, h) - C_1^*)/h^2 \to -0.0936319 = -\frac{1}{8}C_1^*$, immediately suggesting the exact factor $\cos(t/2)$.
   - Conjectured and verified to $10^{-15}$, then proved analytically in 5 lines via Nicholson's Bessel product integral and the Jacobi-Anger expansion: $Q_1(A, t) = \cos(t/2) C_1(2A\sin(t/2))$ for all $A, t \in \mathbb{R}$.
   - **Dead end refuted:** Tested whether $\langle \phi, K_B^* U_t^* Z U_t K_B \phi \rangle$ admits an analogous closed-form shift formula for $\phi = \phi_1 = \sqrt{3}\cos\theta$; numerically refuted (`0.2388` vs `0.3489` naive and `0.2462` shifted) due to the $\frac{1}{4\sin^2\theta}$ centrifugal term in $\Delta$ on $S^2$.

4. **Symmetry, Revival, and Spectral Bounds (Theorems 2-3):**
   - Proved exact $2\pi$-periodicity (triangular numbers $T_j = j(j+1)/2 \in \mathbb{Z}_{\ge 0}$), $\mathbb{Z}_2 \times \mathbb{Z}_2$ symmetries, half-revival corner vanishing on $\{0, \pi\}^2$, exact $s = \pi$ anti-unitary parity $P(U_\pi K_A 1) = \overline{U_\pi K_A 1}$, and the sharp $t$-RMS ceiling $\frac{1}{6}$ (attained at $\frac{\phi_0 + \phi_1}{\sqrt{2}}$).
   - **Refinement of small-impulse no-go radius:** Monomial expansion $K_B = \sum (iB)^m Z^m/m!$ gave $R_0 \approx 2.21$. Pivoted to the Legendre-Bessel expansion $K_B = \sum (2m+1) i^m j_m(B) P_m(Z)$ with Poisson's bound $|j_n(x)| \le |x|^n/(2n+1)!!$ and Wallis's product $< \frac{\pi}{2} < \frac{8}{5}$, improving the unconditional certified radius to $R_0 = \frac{7}{2}$ (all $s, t \ge 0$).

5. **Hostile Audit of Pure-Rational Verifier:**
   - Replaced naive truncation formatting with strictly outward-rounded integer formatting in `iv_fmt`.
   - Replaced `time.monotonic()` with `time.monotonic_ns()` so zero floating-point values exist anywhere in `verify_certificate.py`.
   - Added lower-bound sign check $P_9(968/1000) < 0$ so $\frac{968}{1000} < x_{\max}(9) < \frac{9682}{10000}$ is certified two-sidedly.
   - Verified exact telescoping $L^2$-spill proof for the finite-step rational propagator in Theorem 5 (total $L^2$ error $< 10^{-7}$, unitarity check $|\|\psi_{\mathrm{approx}}\|^2 - 1| < 10^{-7}$).
   - Confirmed `34/34 PASSED` under `python3 -I -B` and exit code `2` under `python3 -I -B -O`.
