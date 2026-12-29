# PC-91271 Technical Results Summary

**Problem:** Physics Commons PC-91271 (Issue #11399) — *Can slowly decoupling radiation damp primordial gravitational waves more than free streaming?*
**Status:** **Partial progress** (four theorems with written proofs; 378 exact theorem checks + 13 adversarial negative controls = 391 total, zero floating-point operations).

## Proved Theorems

1. **Theorem 1 (Global Wick-Rotated Volterra Contraction & Exact $Z_0(f)$ Enclosures).**
   - On $x = -i t$ ($t > 0$), $g_a(t) = 2 t e^{-t} \frac{d}{dt} h_a(-i t)$ solves $(I + \mathcal{Q}_a) g_a = g_{\mathrm{free}}$ with $\lim_{t\to\infty} g_a(t) = Z_a$. Lemma 2.0 continues the full solution $h_a$ to the closed fourth quadrant and bounds it there; Lemma 2.1(1) proves this identity by contour rotation.
   - Exact Frullani + telescoping rational proof of the Weinberg first-order constant $\kappa_0 = \frac{5}{9}$.
   - Global operator norm: $\|\mathcal{Q}_a\|_{g_{\mathrm{free}}} \le \|\mathcal{Q}_0\|_{g_{\mathrm{free}}} = \frac{5}{9} f \le \frac{5}{9} < 1$ for **all** $(f, p, a) \in (0, 1] \times (0, 1] \times [0, \infty)$.
   - Global $p$-independent weighted norm ($w_1(t) = g_{\mathrm{free}}(t)(3 + t^{-1})$): $\|\mathcal{Q}_a\|_{w_1} \le \frac{5}{6} f \le \frac{5}{6} < 1$ for **all** $(f, p, a) \in (0, 1] \times (0, 1] \times [0, \infty)$, with $\kappa_1^{\mathrm{inv}} \le 0.696907 < \frac{11}{15}$.
   - Global positivity $g_0(t) \ge (1 - \frac{5}{9} f) g_{\mathrm{free}}(t) > 0$, uniform bound $|g_a(t)| \le (1 - \frac{5}{9} f)^{-1} g_{\mathrm{free}}(t)$, and exact rational bounds
     $$
     1 - \frac{5}{9} f \le Z_0(f) \le 1 - \frac{5}{9} f + \frac{25}{81} f^2, \qquad 1 - Z_0(f) \ge \frac{20}{81} f \qquad \forall f \in (0, 1].
     $$

2. **Theorem 2 (Explicit Uniform-in-$f$ Large-Opacity Resolution for All $0 < p \le 1$).**
   - For **all** $0 < f \le 1$ and **all** $0 < p \le 1$ (including $p = 1$, with no $p \uparrow 1$ degeneration),
     $$
     a \ge \frac{228}{p}\left(\frac{2 \cdot 18^p}{15 p} + \frac{97}{100}\right) \implies \mathcal{P}_a > \mathcal{P}_0.
     $$
   - Explicit benchmarks: $a \ge 660$ at $p = 1$ (all $0 < f \le 1$), $a \ge 960$ at $p = 1/2$ (all $0 < f \le 1$).

3. **Theorem 3 (Explicit Small-Abundance Resolution).**
   - **(3a, all $0 < p < 1$, all $a > 0$):** $\Re(Z_a) > Z_0(f) > 0$ and $\mathcal{P}_a > \mathcal{P}_0$ for all $0 < f \le \frac{1}{64} 4^{-p}(2^p - 1)\cos(\frac{\pi p}{2})$ (upgrading the proposers' non-explicit existential small-$f$ result to an explicit certified region via the one-line angle bound $|1 - E_a| \le \sec(\pi p/2)\Re(1 - E_a)$).
   - **(3b, critical $p = 1$, all $a \ge 1$):** $\Re(Z_a) > Z_0(f) > 0$ and $\mathcal{P}_a > \mathcal{P}_0$ for all $0 < f \le \frac{1}{3000}$.

4. **Theorem 4 (Exact Collisionless Indicial Phase Transition & Volterra Barrier).**
   - The collisionless indicial equation $r^2 + r + \frac{8f}{5} = 0$ has real roots for $0 < f \le \frac{5}{32}$ and complex-conjugate roots for $\frac{5}{32} < f \le 1$ (including $f = 0.40523$), with critical abundance $f_{\mathrm{crit}} = \frac{5}{32} = 0.15625$. This is a statement about the roots of the leading Euler equation only.
   - An explicit $2 \times 2$ Volterra barrier ($\|Q_0\|_\infty = \frac{1}{2} < \frac{5}{9}$, $|E_{ij}| = 1$, $Z_a = \frac{8}{15} < \frac{16}{25} = Z_0$) shows that $|E_a| \le 1$ and $\|\mathcal{Q}_0\| \le \frac{5}{9}$ alone cannot establish $|Z_a| \ge Z_0$ without using the multiplicative/oscillatory structure of $E_a$.

## Verification Summary

- Verifier: `verify_certificate.py` (pure Python stdlib: `sys`, `fractions`; 96-bit outward-rounded dyadic rational intervals; zero float literals or references).
- `python3 -I -B verify_certificate.py`: exit `0`, **378 theorem checks + 13 negative controls = 391 total**.
- `python3 -I -B -O verify_certificate.py`: fail-closed exit `2`.

## Heuristic Observation (Not a Proved Result)

The previous version claimed that a collisionless adjoint Green's function $\Psi_0(\tau)$ oscillates infinitely often as $\tau \to 0^+$ for every $f > \frac{5}{32}$. This claim is withdrawn as a proved result. It remains only a heuristic observation in Section 6 of `proof.md`: the indicial roots do not show that a nonzero oscillatory component is present.

## What Remains Open

The global inequality $\mathcal{P}_a \ge \mathcal{P}_0$ remains open in the intermediate compact region of moderate-to-large abundance $f \in (f_*(p), 1]$ and intermediate opacity $a \in (a_0(f, p), a_*(p))$ (and for $p = 1$, small $a \in (0, 1)$ at uniform $f$), where numerical scans strongly support $\Re(Z_a) > Z_0$ and $\partial_a \mathcal{P}_a > 0$ throughout.
