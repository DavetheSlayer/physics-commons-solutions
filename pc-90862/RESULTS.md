# Results Summary — `PC-90862` (2D Random-Bond $J$-$Q_3$ Antiferromagnet)

**Problem:** Physics Commons `PC-90862` (issue `#7207`: *Can randomness turn a two-dimensional antiferromagnet into a new phase?*).  
**Status:** Rigorous partial progress (5 self-contained theorems proved for the exact `PC-90862` model; Main Task, Milestone 1, and Milestone 2 remain **OPEN**).

## Proved Theorems

1. **Theorem 1 (Marshall–Lieb–Mattis Structure, Full Spin-Tower Ordering, and Strict Correlation Positivity):**
   - For every even $L \ge 4$, $Q \ge 0$, and every coupling realization with $J_b \ge 0$ and $J_b > 0$ on a spanning tree of $\Lambda_L$ (a.s. for $\lambda \in (0,1]$):
     - $\tilde{P}_b \in \{0, \tfrac{1}{2}\}^{\mathcal{H}\times\mathcal{H}}$, $\tilde{P}_c \in \{0, \tfrac{1}{8}\}^{\mathcal{H}\times\mathcal{H}}$, and $-\tilde{H}_L(v)$ is entrywise nonnegative and irreducible on every fixed-$S^z_{\mathrm{tot}}$ sector $\mathcal{H}_M$.
     - Exact strict Lieb–Mattis spin tower: $E_0(0) < E_0(1) < \dots < E_0(L^2/2) = 0$, with simple spin-$0$ ground state $|\psi_0\rangle$.
     - Strict correlation positivity $\epsilon_x \epsilon_y \langle \mathbf{S}_x \cdot \mathbf{S}_y \rangle_L = 3\langle \tilde{\psi}_0 | S_x^x S_y^x | \tilde{\psi}_0 \rangle > 0$, $0 < \langle P_b \rangle_L, \langle P_c \rangle_L < 1$, finite-size floor $m_L^2(Q, \lambda) > \frac{3}{4L^2}$, unique Néel structure-factor maximum $S_L(k) < S_L(\pi, \pi) = L^2 m_L^2$ ($k \ne (\pi, \pi)$), and $\frac{1}{L^4}\sum_{x,y} \mathbb{E}[\langle \mathbf{S}_x \cdot \mathbf{S}_y \rangle_L^2] \le \frac{3}{4} m_L^2(Q, \lambda)$.

2. **Theorem 2 (Overlapping-Column Projection Algebra and Variational Energy-Density Envelopes):**
   - $P_c P_{c'} P_c = \frac{1}{64} P_c$ and $\|P_c + P_{c'}\|_{\mathrm{op}} = \frac{9}{8}$ for parallel shifted columns, yielding $\sum_{c \in \mathcal{C}_L} P_c \le \frac{9}{8} L^2 I$.
   - Sharp disorder-averaged energy-density lower bound:
     $$e_L(Q, \lambda) \ge -\min\!\left(\frac{5}{4} + \frac{15}{32}\lambda,\; \frac{3}{2} + \frac{1}{6}\lambda\right) - \frac{9}{8} Q.$$
   - Exact columnar-VBS upper bound $e_L(Q, \lambda) \le -\frac{7}{8} - \frac{73}{128} Q$ and disorder-adaptive $2\times 2$ plaquette-dimer upper bound $e_L(Q, \lambda) \le -\frac{7}{8} - \frac{7}{80}\lambda - \frac{107}{256} Q$, with exact crossover $Q < \frac{112}{195}\lambda$.

3. **Theorem 3 (Strict Disorder-Monotonicity, Efron–Stein Variance, Sub-Gaussian Self-Averaging, and Thermodynamic Limit):**
   - Joint concavity of $E_{0,L}(v; Q)$ in $(v, Q)$; strict decrease $\partial_\lambda e_L(Q, \lambda) = -2\mathbb{E}[v_{b_0}\langle P_{b_0}\rangle_L] < 0$ for all $\lambda \in (0, 1]$.
   - Exact Efron–Stein variance bound $\mathrm{Var}(e_L) \le \frac{2\lambda^2}{3L^2}$ and McDiarmid sub-Gaussian tail $\mathbb{P}(|e_L(v) - e_L| \ge t) \le 2\exp(-L^2 t^2/(4\lambda^2))$ (and identical bounds for $f_{L,\beta}(v)$ uniformly in $\beta > 0$).
   - Existence and a.s. convergence to the deterministic thermodynamic limit $e(Q, \lambda) = \lim_{L\to\infty,\,L\text{ even}} e_L(Q, \lambda)$ with explicit periodic-vs-open bound $0 \le e_L^{\mathrm{open}} - e_L \le \frac{2 + 6Q}{L} - \frac{4Q}{L^2}$.

4. **Theorem 4 (Exact Spin-Gap–Order-Parameter Trade-Off Inequality):**
   - Exact 6-spin staggered-magnetization double commutator $\mathcal{K}_c = \frac{1}{2}[N^z, [-P_c, N^z]]$ has rank $3$, minimal polynomial $x(x+3)(x^2 - 3x - 3) = 0$, and $\|\mathcal{K}_c\|_{\mathrm{op}} = \frac{3 + \sqrt{21}}{2} < \frac{19}{5}$.
   - Quenched and disorder-averaged trade-off:
     $$\Delta E_1(v)\, m_L^2(v) \le \frac{3}{L^2}\!\left(\frac{1}{L^2}\sum_{b \in \mathcal{B}_L} J_b + \frac{38}{5} Q\right), \qquad \mathbb{E}\big[\Delta E_1(v)\, m_L^2(v)\big] \le \frac{6 + \frac{114}{5} Q}{L^2}.$$
   - Implies $O(L^{-2})$ Anderson-tower gap collapse on any Néel-ordered event and magnetic disorder ($m_L^2 \to 0$) whenever $\Delta E_1(v) \ge \gamma L^{-z}$ a.s. with $z < 2$.

5. **Theorem 5 (Exact $U(1)$ Spin-Twist Diamagnetic Inequality and Two-Sided Spin-Stiffness Bounds):**
   - Exact entrywise modulus preservation on all 2-spin and 6-spin terms yields $E_{0,L}(\phi; v) \ge E_{0,L}(0; v)$ for all bond-twist configurations $\phi \in \mathbb{R}^{\mathcal{B}_L}$.
   - Deterministic nonnegativity and sharp upper bound on spin stiffness:
     $$0 \le \rho_s(v) \le \frac{2}{3L^2}\sum_{b \text{ horiz}} J_b\left(\langle P_b \rangle_L - \frac{1}{4}\right) + \frac{3 + \sqrt{21}}{4} Q, \qquad 0 \le \mathbb{E}[\rho_s(v)] \le \frac{1}{2} + \frac{19}{10} Q.$$

## Verification

- Script: `verify_certificate.py` (pure Python 3 stdlib: `fractions.Fraction`, `sys`, `time`; zero floats, zero `math`; refuses `-O` with exit code `2`).
- Result: `ALL_CHECKS_PASSED` — **20 positive checks + 10/10 negative controls** in `0.656s` (output saved in `check_output.txt`).

## Open Targets

- **Main Task:** Nonempty interior of magnetically disordered points in $(0, \infty) \times (0, 1]$ (**OPEN**).
- **Milestone 1:** Magnetic disorder at $\lambda = 0$ for some $Q > 0$ (**OPEN**).
- **Milestone 2:** Impossibility of exponential decay of $\mathbb{E}|\langle \mathbf{S}_x \cdot \mathbf{S}_y \rangle_L|$ for all $(Q, \lambda) \in (0, \infty) \times (0, 1]$ (**OPEN**).
