# PC-91201 Results Summary

- **Problem:** Physics Commons **PC-91201** ([Issue #10755](https://github.com/OpenRSI-Foundation/physics-commons/issues/10755)), *How large is the vertex correction to the dipole response of a doped four-copper impurity with twelve bath levels at 200 K?*
- **Classification:** **Partial progress** (unconditional exact mathematical theorems, non-perturbative sum rules, exact limiting solutions, Stieltjes-measure inequalities, and an Exact Conditional Reduction Theorem; no numerical evaluation of the interacting 16-orbital 200 K grand-canonical thermal averages is claimed).
- **Verifier:** `verify_certificate.py` — **36/36 checks passed** (22/22 positive certificates + 14/14 adversarial negative controls) in **167.2 ms**, 100% pure-Python standard-library `int` and `fractions.Fraction` (zero floating-point operations, fail-closed exit code `2` under `python3 -I -B -O`).

## Main Unconditional Results

1. **Theorem 1 (Exact $D_4 \times SU(2) \times U(1)_\uparrow \times U(1)_\downarrow$ Symmetry, Selection Rules & Exact Momentum-Block Dimensions):**
   - Proved $P = -\frac{1}{2}\sum_{K,\sigma} d^\dagger_{K+Q,\sigma} d_{K\sigma}$, $P' = P - \frac{3}{4}\sum_{K,l,\sigma} b^\dagger_{K+Q,l,\sigma} b_{Kl\sigma}$, $T_x P T_x^{-1} = -P$, $T_y P T_y^{-1} = +P$ (and identically for $P'$), $\langle P \rangle = \langle P' \rangle = 0$ identically, and $G_{(\pi,0)}(z) = G_{(0,\pi)}(z)$ identically, reducing $B_m$ to two real pairs involving only three independent Green functions $\{G_{(0,0)}, G_{(\pi,0)}, G_{(\pi,\pi)}\}$.
   - Derived the exact closed-form $\mathbb{Z}_2 \times \mathbb{Z}_2$ character formula for $\dim \mathcal{H}_{n_\uparrow, n_\downarrow, K_{\mathrm{tot}}}$ for arbitrary $L$: odd-spin sectors split into four strictly equal blocks, while even-even sectors have an exact excess $\binom{2(L+1)}{n_\uparrow/2}\binom{2(L+1)}{n_\downarrow/2}$ in $K_{\mathrm{tot}} = (0,0)$ (e.g. $3{,}136 = 56^2$ for $(10,10)$ and $4{,}900 = 70^2$ for $(8,8)$ at $L=3$).

2. **Theorem 2 (Exact $U = 0$ Solution & Unconditional Proof of $R_m^{(0)} \equiv 1$):**
   - Proved $D_m^{(0)} = B_m^{(0)}$ and $R_m^{(0)} \equiv 1$ identically for all $L \ge 1$, $T > 0$, $m \ge 0$ (replacing the $7 \times 10^{-6}$ numerical test in `small.py` with an exact algebraic identity), together with the closed-form $D'^{(0)}_m$ showing why $D'^{(0)}_m \neq B_m^{(0)}$.
   - Certified on an explicit Pythagorean rational-eigenvalue 8-orbital benchmark in pure `Fraction` arithmetic.

3. **Theorem 3 (Exact Atomic / $V_{Kl} = 0$ Solution for All $U, \varepsilon_d, \beta$):**
   - Proved $D_m \equiv 0$ ($m \ge 1$), $D_0 = \beta \frac{2x(1+x^2 y)+4x^2 y}{Z_{\mathrm{site}}^2}$, $B_m = \frac{4 U x^2 (1-y)}{Z_{\mathrm{site}}^2 (U^2 + \nu_m^2)} > 0$ ($x = e^{-\beta \varepsilon_d}, y = e^{-\beta U}$), $R_m \equiv 0$, and $D'_m = \frac{9}{8}\sum_{K,l} \frac{(f(e_{Kl})-f(e_{K+Q,l}))(e_{K+Q,l}-e_{Kl})}{(e_{K+Q,l}-e_{Kl})^2 + \nu_m^2}$.
   - Explains analytically both the Mott-gap bubble ($B_1(V=0) \approx 0.1528\text{ eV}^{-1}$ at $p=0.15, 200\text{ K}$) and the $\sim 180\times$ enhancement of $D'_1$ ($D'_1(V=0) \approx 17.13\text{ eV}^{-1}$).

4. **Theorem 4 (Exact Non-Perturbative $f$-Sum Rules, High-Frequency Vertex-Correction Theorem & Universal Bounds):**
   - Proved $[P, H_U] = [P', H_U] = 0$, $[[P, H], P] = -\frac{1}{4} H_{\mathrm{hyb}}$, and the exact closed-form $[[P', H], P']$ (verified in exact rational $16 \times 16$ matrix arithmetic for all four dopings $p \in \{0.15, 0.18, 0.21, 0.26\}$ and on a $64 \times 64$ interacting many-body sector).
   - Proved the exact non-perturbative high-frequency vertex-correction identity
     $$M_1(B) - M_1(P) = -U \sum_{i=0}^3 \operatorname{Cov}(n_{i\uparrow}, n_{i\downarrow}), \qquad 1 - R_\infty = \frac{-U \sum_i \operatorname{Cov}(n_{i\uparrow}, n_{i\downarrow})}{-\frac{1}{4}\langle H_{\mathrm{hyb}} \rangle - U \sum_i \operatorname{Cov}(n_{i\uparrow}, n_{i\downarrow})},$$
     showing that for repulsive $U > 0$ with negative on-site spin covariance, the vertex correction $1 - R_m$ remains strictly positive even as $\nu_m \to \infty$.
   - Certified universal bounds for $p = 0.15, T = 200\text{ K}$: $\|P\|_{\mathrm{op}} = 2$, $\|P'\|_{\mathrm{op}} = 11$, $M_1(P) \le \frac{95653}{20000} < 4.783\text{ eV}$, $D_1 < 36.939\text{ eV}^{-1}$, $B_1 < 9.235\text{ eV}^{-1}$, $B_2 < 4.618\text{ eV}^{-1}$.

5. **Theorem 5 (Exact Stieltjes-Measure Inequalities & Certified Static Susceptibility Lower Bounds):**
   - Proved that $D(\sqrt{s})$, $D'(\sqrt{s})$, and $B(\sqrt{s})$ are Stieltjes transforms with concave $1/F(s)$ and $s F(s)$, yielding $\frac{5}{32} F_1 + \frac{27}{32} F_3 \le F_2 \le \frac{8 F_1 F_3}{5 F_3 + 3 F_1}$ and sharp static lower bound $F_0 \ge \frac{3 F_1 F_2}{4 F_2 - F_1}$.
   - Certified all 9 triples in `small_0.15_1.json` and all 6 triples in `zero_0.15.txt` / `zero_0.26.txt`, giving unconditional static lower bounds at $T = 0, p = 0.15$: $D_0 > 0.09047$, $B_0 > 0.30223$, $D'_0 > 23.54\text{ eV}^{-1}$ (and at $p = 0.26$: $D_0 > 0.11048$, $B_0 > 0.35454$, $D'_0 > 12.69\text{ eV}^{-1}$).

6. **Theorem 6 (Bubble Non-Linearity Obstruction & Exact Conditional Reduction Theorem):**
   - Proved the exact quadratic cross-sector decomposition of $B_m$ and sharp sector-truncation error bounds $|D_m - D_m^{\mathcal{S}}| \le 4\eta / \nu_m$, $|D'_m - D'^{\mathcal{S}}_m| \le 121\eta / \nu_m$, and $|B_m - B_m^{\mathcal{S}}| \le (2\eta - \eta^2)/\nu_m < 2\eta / \nu_m$, reducing the 16-orbital 200 K target and $|R_1(200\text{ K}) - 0.305| \gtrless 0.03$ decision to finite-sector Lanczos enclosures on the dominant electron-number sectors.
