# Results Summary: PC-91246 (Flashing Sawtooth Ratchet Unimodality)

**Problem:** Physics Commons Issue #11147 (*Does the equal-rate flashing sawtooth ratchet always have a single transport peak?*)
**Status:** **Partial progress**

## Proved Theorems

1. **Theorem 1 (Odd-in-$H$ symmetry, global-in-$f$ Neumann series, and known closed-form & Fourier triple-sum representations of $J_3$).**
   - $J(f; a, -H) = -J(f; a, H)$, and the $L^2(\mathbb{T})$ Neumann series $J(f; a, H) = \sum_{m=1}^{\infty} H^{2m+1} J_{2m+1}(f; a)$ converges absolutely and uniformly for all $f \in (0, \infty)$ whenever $|H| < 2\pi a$.
   - With $s = \sqrt{f/2}$, $x = as$, $y = bs$, $h(z) = z\coth z$, $\psi_1(z) = (\coth z - 1/z)/z$, $\psi_2(z) = \coth z/z - 1/\sinh^2 z = 2\psi_1(z) + z\psi_1'(z)$, $D(s) = b h(x) + a h(y)$, $\Delta_1(s) = \psi_1(x) - \psi_1(y)$, and $\Delta_2(s) = \psi_2(x) - \psi_2(y) = 2\Delta_1(s) + s\Delta_1'(s)$:
     $$
     J_3(2s^2; a) = \frac{\Delta_1(s)}{16 D(s)} + \frac{\Delta_2(s)}{64 D(s)^2},
     $$
     This closed form is known: see Rozenbaum et al. (2016), Eqs. (21)–(22), and Rozenbaum et al. (2023), Eqs. (12)–(13), with the equivalence shown in Section 2.4 of `proof.md`. Equivalently (with $w_k = 4\pi^2 k^2$; cf. the Fourier formula in Eq. (4) of Rozenbaum et al. (2016)),
     $$
     J_3(f; a) = \frac{1}{6\pi^3 a^3 b^3} \sum_{\substack{m+n+p=0 \\ m,n,p \ne 0}} \frac{\sin(\pi m a)\sin(\pi n a)\sin(\pi p a)}{m n p} \cdot \frac{f\big(3f + \tfrac{1}{2}(w_m + w_n + w_p)\big)}{(2f + w_m)(2f + w_n)(2f + w_p)}.
     $$
   - Endpoint asymptotics: $J_3(f; a) = \frac{b-a}{720} f + O(f^2)$ as $f \downarrow 0$ and $J_3(f; a) = \frac{b-a}{16 a^2 b^2 f} + O(f^{-3/2})$ as $f \to \infty$. The low-frequency slope is known from Rozenbaum et al. (2016), Eqs. (21) and (24), and Rozenbaum et al. (2023), the unnumbered limit following Eq. (14); the leading high-frequency term is known from Rozenbaum et al. (2016), Eqs. (21) and (28).

2. **Theorem 2 (Strict unimodality of $J_3(f; a)$ for all $a \in (0, 1/2)$).**
   - For every $a \in (0, 1/2)$, $J_3(f; a)$ is strictly positive and strictly unimodal on $(0, \infty)$, with a unique critical point $f_*(a) > 0$, $J_3'(f; a) > 0$ on $(0, f_*(a))$, $J_3'(f; a) < 0$ on $(f_*(a), \infty)$, and $J_3''(f_*(a); a) < 0$.
   - Proved via exact Taylor-positivity certificates for $-H_1$, $2 A_1^2 B_1^2 + H_1$, and $-H_2$ (giving $-2 < (\log g_1(e^v))'' < 0$ and $(\log g_2(e^v))'' < 0$), a self-contained 1D monotone-transport proof of strict log-concavity of $\Delta_1(e^u), \Delta_2(e^u)$, exact differential inequalities for $D(e^u)$, and an exhaustive 4-case exact rational critical-point curvature bound.

3. **Theorem 3 (Weak-potential optimal-rate scaling as $a \downarrow 0$ and near-symmetric limit $a \uparrow 1/2$).**
   - As $a \downarrow 0$:
     $$
     f_*(a) = \frac{15}{4a} + O(a^{-1/2}), \qquad J_3(f_*(a); a) = \frac{1}{32} - \sqrt{\frac{5}{384}\,a} + O(a).
     $$
     This gives a weak-potential $1/a$ optimal-rate scaling distinct from the deep-well $4/a^2$ scaling. The limiting peak value $1/32$ agrees with the known extremely asymmetric limit: Rozenbaum et al. (2016), Eq. (27) and the following sentence, and Rozenbaum et al. (2023), Eq. (14) and the discussion following it.
   - As $a = \frac{1}{2} - \varepsilon \uparrow \frac{1}{2}$, for fixed $z > 0$: $\lim_{\varepsilon \downarrow 0} \varepsilon^{-1} J_3(8z^2; \frac{1}{2} - \varepsilon) = \frac{g_1(z)}{4 h(z)} + \frac{g_2(z)}{16 h(z)^2}$.

4. **Theorem 4 (Global strict two-sided unimodality of the exact current $J(f; a, H)$ on $(0, \infty)$ for small $H$).**
   - For every fixed $a \in (0, 1/2)$, there exists $H_0(a) > 0$ such that for all $0 < H < H_0(a)$, the exact steady current $J(f; a, H)$ has a unique critical point $f_*(a, H) > 0$, with $J'(f; a, H) > 0$ on $(0, f_*(a, H))$, $J'(f; a, H) < 0$ on $(f_*(a, H), \infty)$, and $J''(f_*(a, H); a, H) < 0$.
   - This gives global strict two-sided monotonicity (ruling out all secondary local peaks on $(0, \infty)$) for the exact flashing sawtooth ratchet in the weak-potential regime, for each fixed $a$.

5. **Theorem 5 (Strict log-concavity of the deep-well limit $J_\infty$).**
   - For every $a \in (0, 1/2)$, $J_\infty(f; a) = \frac{f}{4}\frac{\sinh((1/2-a)\sqrt{f})}{\sinh(\sqrt{f}/2)}$ is strictly log-concave in $\log f$ on $(0, \infty)$.

## Prior work and scope of the contribution

- V. M. Rozenbaum, I. V. Shapochkina, S.-Y. Sheu, D.-Y. Yang and S. H. Lin, *High-temperature ratchets with sawtooth potentials*, Phys. Rev. E **94**, 052140 (2016), https://doi.org/10.1103/PhysRevE.94.052140
- V. M. Rozenbaum, I. V. Shapochkina, Y. Teranishi, H. A. Witek and L. I. Trakhtenberg, *Extremely asymmetric sawtooth potential in the ratchet theory*, J. Chin. Chem. Soc. **70**, 209–218 (2023), https://doi.org/10.1002/jccs.202200400

Rozenbaum et al. (2016) already plotted the frequency dependence of this current (Fig. 2) and analyzed its extremely asymmetric limits; Rozenbaum et al. (2023) plot it again in Fig. 4. Starting from this known current, the present package proves strict unimodality of $J_3(f; a)$ for every $a \in (0, 1/2)$ (Theorem 2), gives the asymptotic location $f_*(a) = 15/(4a) + O(a^{-1/2})$ of its peak and the deficit of the peak value as $a \downarrow 0$ (Theorem 3), and extends strict two-sided unimodality to the exact current for each fixed $a$ and sufficiently small $H > 0$ (Theorem 4), using the global-in-$f$ Neumann series of Theorem 1. Theorem 5 gives a separate log-concavity statement for the deep-well limit. The near-symmetric limit in Theorem 3 is a direct consequence of the known formula. No novelty is claimed for the closed form of $J_3$, its Fourier representation, or the leading endpoint coefficients.

## Exact Rational Verification

- Script: `verify_certificate.py` (pure-Python stdlib `fractions.Fraction` / `int`, zero floats).
- `python3 -I -B verify_certificate.py`: exit code `0`, **12/12** main exact rational check suites passed, **14/14** Revision 2 checks passed, **14/14** adversarial negative controls rejected.
- `python3 -I -B -O verify_certificate.py`: fail-closed with exit code `2`.

## What Remains Open

- Extending global strict two-sided unimodality from $0 < H < H_0(a)$ to arbitrary finite $H > 0$ (and uniformly as $a \downarrow 0$ across the transition from $f_* \sim 15/(4a)$ to $f_* \sim 4/a^2$), or finding a counterexample at intermediate/large $H$ (none was found in our exploratory scan of 130 $(a, H)$ pairs plus the $a = 10^{-3}$, $H \in [0.1, 10^6]$ transition sweep).
