# RMPR Research & Verification Log — PC-91271

Sections 1-5 record the original submission and are retained as history. Where they differ from Section 6 (Revision 2), Section 6 describes the current package.

## 1. Startup & Runtime Binding
- **Runtime:** RMPR `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Project workspace:** `/workspace/yang-mills/rmpr4/pc91271_work/`
- **Deliverable package:** `/workspace/yang-mills/rmpr4/pc91271/` (6 files)
- **Source policy:** `literature_enabled` (trusted owner defaults); learned-bank untouched.
- **Target:** Determine whether $\mathcal{P}_a \ge \mathcal{P}_0$ for all $0 < f \le 1$, $0 < p \le 1$, and $a > 0$ in the radiation-era primordial gravitational-wave relaxation model (PC-91271 / Issue #11399).

## 2. Numerical Exploration & Counterexample Screen
- Built an angular Boltzmann transport solver (Gauss-Legendre quadrature on $\mu \in [0, 1]$ with exact Jacobian and stiff BDF/Radau integration).
- Reproduced the Weinberg / proposer benchmark at $f = 0.40523, a = 0$: $Z_0 \approx 0.80305$.
- Confirmed the known damping overshoot ($\mathcal{P}_a < \mathcal{P}_0$) for $p > 1$ (e.g. $p = 1.05, 1.1, 1.5$).
- Across $(f, p, a) \in (0, 1] \times (0, 1] \times (0, 30]$, found no reversal; numerically $\Re(Z_a) > Z_0$ and $\partial_a \mathcal{P}_a > 0$ throughout.

## 3. Structural Breakthrough: Wick-Rotated Volterra Contraction
- Rotated Eq. (1) to the negative imaginary ray $x = -i t$ ($t > 0$), where the threshold $p = 1$ is the exact boundedness boundary $|E_a(-i s, -i t)| = e^{-a\cos(\pi p/2)(s^{-p}-t^{-p})} \le 1$.
- Eliminated exponential growth via $g_a(t) = 2 t e^{-t} \frac{d}{dt} h_a(-i t)$, obtaining the pure Volterra equation $(I + \mathcal{Q}_a) g_a = g_{\mathrm{free}}$ with strictly positive collisionless kernel $Q_0(t, s) > 0$, pointwise domination $|Q_a(t, s)| \le Q_0(t, s)$, and exact limit $Z_a = \lim_{t\to\infty} g_a(t)$.
- Evaluated the exact asymptotic ratio $\kappa_0 = \lim_{t\to\infty} \frac{(\mathcal{Q}_0 g_{\mathrm{free}})(t)}{f\,g_{\mathrm{free}}(t)} = \frac{5}{9}$ analytically via Frullani's integral, power-series expansion, telescoping partial fractions, and exact $\log 2$ cancellation.
- Discovered that $R(t) = \frac{(\mathcal{Q}_0 g_{\mathrm{free}})(t)}{f\,g_{\mathrm{free}}(t)}$ stays strictly below $\frac{5}{9}$ for all $t > 0$, yielding the global contraction $\|\mathcal{Q}_a\|_{g_{\mathrm{free}}} \le \|\mathcal{Q}_0\|_{g_{\mathrm{free}}} = \frac{5}{9} f \le \frac{5}{9} < 1$ across the entire physical parameter set $(0, 1] \times (0, 1] \times [0, \infty)$.
- Constructed the $p$-independent weight $w_1(t) = g_{\mathrm{free}}(t)(3 + t^{-1})$ and proved $\|\mathcal{Q}_a\|_{w_1} \le \frac{5}{6} f < 1$ globally.

## 4. Derived Unconditional Theorems & Barrier Analysis
- **Theorem 2 (Large $a$, all $0 < f \le 1$, all $0 < p \le 1$):** Swapped integration order in $1 - Z_a$ and integrated the explicit $\tau$-integral $\mathcal{I}_a(s)$ by parts once, eliminating $p \uparrow 1$ degeneration and cancelling $f$ against $1 - Z_0(f) \ge \frac{20}{81} f$. Certified explicit thresholds ($a \ge 660$ at $p = 1$, $a \ge 960$ at $p = 1/2$, closed form for all $p \in (0, 1]$).
- **Theorem 3 (Explicit small $f$):** Proved the one-line angle bound $|1 - E_a| \le \sec(\pi p/2)\Re(1 - E_a)$ (from $\cos v + u|\sin v|/v \le 1 + u < e^u$) and combined it with the global $w_1$-contraction and certified 2D dyadic box lower bounds to obtain explicit thresholds for all $0 < p < 1, a > 0$ (Theorem 3a) and critical $p = 1, a \ge 1$ via $v = 1/s$ oscillatory averaging (Theorem 3b).
- **Theorem 4 (Adjoint phase transition & barrier):** Diagnosed why the collisionless adjoint Green's function $\Psi_0(\tau)$ changes sign for $f > \frac{5}{32} = 0.15625$ (exact indicial transition $r^2 + r + \frac{8f}{5} = 0$), and constructed an explicit $2 \times 2$ Volterra barrier ($\|Q_0\|_\infty = \frac{1}{2} < \frac{5}{9}$, $|E_{ij}| = 1$, $Z_a = \frac{8}{15} < \frac{16}{25} = Z_0$).

## 5. Exact Zero-Float Verification & Hygiene Audit
- Implemented `verify_certificate.py` using only Python stdlib (`sys`, `fractions`) and 96-bit outward-rounded dyadic rational interval arithmetic.
- Exploited exact monotonicity of $\Phi(t, \tau) e^\tau$ (strictly increasing in $\tau$, strictly decreasing in $t$, and strictly decreasing on the diagonal $\tau = t$) to eliminate interval wrapping.
- Verified:
  - `python3 -I -B verify_certificate.py`: exit `0`, **354 theorem checks + 8 adversarial negative controls = 362 total** (~2.1 s CPU).
  - `python3 -I -B -O verify_certificate.py`: fail-closed exit `2`.
  - AST audit: 0 float literals, 0 `float` references, 0 tabs, 0 guillemets.

## 6. 2026-12-29 — Revision 2 (response to maintainer review)

- **Runtime:** RMPR `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`), the same version as the original project. Revision work was kept in a separate copy of the package.
- **Point 1 (fixed):** The original Lemma 2.1(1) rotated the amplitude integral without proving continuation and decay for the full solution; the proposers' baseline rotation covered only the first-order-in-$f$ term. Added Lemma 2.0: Picard iteration constructs $h_a$ holomorphically in $-\pi/2 < \arg z < 0$, continuously up to both boundary rays away from $0$, and a Gronwall estimate along each ray gives $|h_a'(z)| \le C e^{|\Im z|}/(1+|z|)$ uniformly in the angle. Reproved (11) by showing that both circular arcs vanish.
- **Point 2 (weakened):** Withdrew the claim in Section 4 and in the original Theorem 4 that the indicial transition forces an adjoint Green's function $\Psi_0(\tau)$ to oscillate. Theorem 4 now states only the indicial transition and the $2\times2$ barrier. The oscillation is recorded as a heuristic observation in `proof.md`.
- **Verification:** `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt`: exit `0`, **378 theorem checks + 13 negative controls = 391 total**. A rerun was byte-identical, and `python3 -O verify_certificate.py` exited `2`.
