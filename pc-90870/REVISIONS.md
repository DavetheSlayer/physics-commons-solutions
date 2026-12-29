# Revisions: PC-90870 (issue #8003)

## Revision 2 (2026-12-28): response to the maintainer review of 2026-12-26 (@Schuture)

Each point was checked independently, with exact arithmetic where possible.

### Point 1: prefactor of u_lin and the temperature asymptotics (Theorem 2). Verdict: fixed.
- Check: $\iint|y-y'|\tilde\rho\tilde\rho = 2\iint_{y'<y}(y-y')\tilde\rho\tilde\rho = 4\int y(\tilde F - \tfrac{1}{2})\tilde\rho\,dy$. So the integration by parts in the virial derivation produces $\tfrac{1}{4}\iint|y-y'|\tilde\rho\tilde\rho$, and the energy expansion $\tfrac{1}{2}\int(y + \tilde F - \tfrac{1}{2})^2\tilde\rho\,dy = \tfrac{1}{24} + u_{\mathrm{quad}} + u_{\mathrm{lin}}$ holds with the same prefactor. The maintainer is right. Verified exactly on discrete measures with ties and on piecewise-uniform densities (`P16`); the old prefactor $\tfrac{1}{2}$ fails both identities (`N13`).
- Change: $u_{\mathrm{lin}} = \tfrac{1}{4}\iint|y-y'|\tilde\rho(y)\tilde\rho(y')\,dy\,dy'$ throughout. The virial $\theta = 2u_{\mathrm{quad}} + u_{\mathrm{lin}}$ and the energy $e - \tfrac{1}{24} = \tfrac{\theta}{2} + u_{\mathrm{quad}} + u_{\mathrm{lin}}$ now hold as written, and the temperature bounds are unchanged.
- Low temperature: $u_{\mathrm{lin}} = \theta + o(\theta)$ is correct with the $\tfrac{1}{4}$ prefactor: $u_{\mathrm{lin}}/\theta \to \int_{-1}^{1}x\operatorname{artanh}x\,dx = 1$, certified by exact telescoping partial sums (`P17`). Self-found extra error: the limiting profile is $\tfrac{1}{8}\operatorname{sech}^2(\xi/4)$, not $\tfrac{1}{4}\operatorname{sech}^2(\xi/4)$, which has mass 2 (`N14`).
- High temperature: $u_{\mathrm{lin}} = \tfrac{1}{2}\sqrt{\theta/\pi} + O(1)$, $u_{\mathrm{quad}} = \tfrac{\theta}{2} - \tfrac{1}{2}u_{\mathrm{lin}}$, $e = \theta + \tfrac{1}{4}\sqrt{\theta/\pi} + O(1)$ and $\theta(e) = e - \tfrac{1}{4}\sqrt{e/\pi} + O(1)$. All coefficients agree with the review (`P18`); the old law $e - \sqrt{e/\pi}$ is rejected (`N15`).
- The asymptotics are now labelled leading-order, resting on rescaling limits that are sketched rather than proved with full error control.

### Point 2: strict convexity of the free energy (Theorem 2). Verdict: fixed.
- Check: the counterexample is correct. $u_{\mathrm{quad}}$ is linear in the density, $u_{\mathrm{lin}}$ is concave along linear mixtures (the kernel $|y-y'|$ is conditionally negative definite), and mixing lowers the entropy term by at most $\theta\ln 2$. Exact block version (`N16`): unit uniform blocks at $\pm 4$ with $\theta = 1$. The mixture raises $u_{\mathrm{lin}}$ above the chord by $\tfrac{1}{8}(2a - \tfrac{1}{3}) = \tfrac{23}{24}$, while the entropy drops by $\ln 2 < \tfrac{7}{10}$ (certified by a rational lower bound for $e^{7/10}$). The Gaussian version in the review gives $a/4 - 1/(4\sqrt{\pi})$ by the same computation.
- Change: replaced by strict displacement convexity. Entropy is displacement convex (McCann, Adv. Math. 128 (1997), Theorem 2.2; checked in the paper). $u_{\mathrm{lin}}$ is affine and $u_{\mathrm{quad}}$ is strictly convex along monotone transport (`P19`). The Boltzmann–Poisson–harmonic equation is the Euler–Lagrange equation of $\mathcal{F}_\theta$ (this again needs the $\tfrac{1}{4}$ prefactor), so its solution is the unique minimizer. Monotonicity then follows from an exchange argument: comparing minimizers at $\theta_1 < \theta_2$ gives $\mathcal{V}(\theta_2) \ge \mathcal{V}(\theta_1)$, hence $E(\theta_2) - E(\theta_1) \ge \tfrac{1}{2}(\theta_2 - \theta_1)$. The first-variation regularity is standard and is not reproduced. The earlier claim $dE/d\theta > \tfrac{1}{2}$ is replaced by this difference inequality.

### Point 3: scope of Theorem 3(4) and the energy range. Verdict: weakened (claims limited) and range fixed.
- Check: `P10`/`P11` treat exactly one rational angle per $N$: $(\tfrac{4}{5}, \tfrac{3}{5})$ for $N = 3, 4$; $(\tfrac{12}{13}, \tfrac{5}{13})$ for $N = 5, 6, 7$; $(\tfrac{24}{25}, \tfrac{7}{25})$ for $N = 8$; and $(\tfrac{40}{41}, \tfrac{9}{41})$ for $N = 12$. For $N = 3$, ellipticity at all angles was already proved analytically in Part 3.
- Change: Theorem 3(4), its Section 1 summary, the section title, RESULTS.md and the issue now state only these certified angles. All other angles and all other $N \ge 12$ are called numerical evidence, and the claim that Milestone 2 via $\gamma_{N,\tau}$ is rigorously obstructed is withdrawn.
- Numerical evidence (exact Sturm counts at sampled Pythagorean angles; scratch only, not part of the certificate):
  - $N = 4, \dots, 8$: elliptic at all 8 sampled angles.
  - $N = 9, 10, 11$: change type within $(0, \pi/N)$.
  - $N = 12$: unstable at the 5 sampled angles.
  - This $\tau$-dependence is why a single-angle certificate cannot be extended. `N18` records $N = 10$: elliptic at $(\tfrac{399}{401}, \tfrac{40}{401})$ and unstable at $(\tfrac{40}{41}, \tfrac{9}{41})$.
- Energy range: $E_0(N)/N^3 = \tfrac{1}{24}(1 - \tfrac{1}{N^2})$, $\Delta E(\tau) \to 0$ as $\tau \to 0^+$ and $\Delta E \to \infty$ as $\tau \to (\pi/N)^-$ (proof added to Part 1). So $E_{\mathrm{rel}}/N^3$ ranges over $((1 - 1/N^2)/24, \infty)$. Values below $\tfrac{1}{24}$ are attained for $N = 3..12$ (`P20`), and the old range $(\tfrac{1}{24}, \infty)$ is rejected (`N17`).

### Wording
- Removed "Unconditional" from the proof title and the Section 1 heading, and removed "unconditional" from the claims whose scope changed.
- Removed "rigorously obstructing", "Krein-collision obstruction at $N \ge 12$" and similar phrases.

### Verifier
- `verify_certificate.py`: 38 checks (20 positive `P01`–`P20`, 18 negative `N01`–`N18`). Uses the standard library and exact `Fraction`/`int` arithmetic only.
- The `time` import and the elapsed-time line were removed.
- `GOMAXPROCS=1 python3 verify_certificate.py` exits 0, and a rerun is byte-identical to `check_output.txt`. `python3 -O` exits 2.
