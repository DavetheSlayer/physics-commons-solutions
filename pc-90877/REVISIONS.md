# REVISIONS: PC-90877 (physics-commons issue #7988)

## Revision 2 (2026-12-28): answer to the review by @Schuture

Both points were checked independently before editing. Both were correct.

### Point 1: the alpha > 1 case of Theorem 4(1)
**Verdict: correct. Fixed by restricting the claim.**

- The check: with $p = 2/\alpha$, $(1-\cos s)s^{-p} \le 2s^{-p}$ is integrable at infinity when $p > 1$. When $p \le 1$ ($\alpha \ge 2$), each period $[2\pi k, 2\pi(k+1)]$ with $k \ge 1$ contributes at least $1/(k+1)$, and the harmonic series diverges. At the small-$s$ end, $(1-\cos s)s^{-p} \le s^{2-p}/2$ is integrable when $\alpha > 2/3$, so it is harmless for $\alpha > 1$. The true second-order integral $\int_0^\infty(1-\cos\omega\tau)e^{-D_0(\tau)/2}d\tau$ has no small-$\tau$ problem, since $e^{-D_0/2} \le 1$, but its large-$\tau$ tail is bounded below by a constant times $(\omega_R\tau)^{-2/\alpha}$. So $\Sigma^{(2)}(\omega) = +\infty$ for $\alpha \ge 2$ and no finite $c_\alpha$ exists.
- The change: in `proof.md` (Theorem 4(1) and its proof), `RESULTS.md` and the issue text, the IR-relevant case is now $1 < \alpha < 2$, with the explicit constant $c_\alpha = \frac{2\pi}{\alpha}e^{-2\gamma_E/\alpha}\omega_R^{-2/\alpha}J(\alpha)$ and $J(\alpha) = \frac{\pi}{2\Gamma(2/\alpha)\sin(\frac{\pi}{2}(\frac{2}{\alpha}-1))}$. A new bullet states $\Sigma^{(2)}(\omega) = +\infty$ for $\alpha \ge 2$. At finite $\beta$ the second-order coefficient $\Sigma^{(2)}_\beta(\omega_n) \le \beta$ is finite, and by Fatou's lemma it tends to $+\infty$ as $\beta \to \infty$.
- Related clarification: $\Sigma^{(2)}$ is now defined directly as the $\beta = \infty$ Gaussian integral. The earlier definition $\lim_{E_J\downarrow0}E_J^{-2}\lim_{\beta\to\infty}\Sigma_\beta$ silently interchanged limits, and that interchange is not proved.
- The verifier no longer lists $\alpha = 2$ as a "relevant" test point. T4.3 certifies the convergence window $2/3 < \alpha < 2$ and the harmonic divergence for $\alpha \ge 2$. NC13 rejects a finite constant at $\alpha = 2$, since the exact $H_{1024}$ exceeds the proposed bound 5. NC14 rejects the unrestricted "$\alpha > 1$" claim at $\alpha = 2, 3$.

### Point 2: the expansion of mu(1, gamma)
**Verdict: correct. Relabelled as formal second-order perturbation theory; citation added.**

- What is proved: the second-order coefficient. At $\alpha = 1$, $E_J^2\Sigma^{(2)}(\omega)/K(\omega) \to \pi^4e^{-2\gamma_E}\gamma^2$, using the $D_0$ asymptotics with explicit remainder and dominated convergence.
- What is not proved: $\mu(1,\gamma) = 1 - \pi^4e^{-2\gamma_E}\gamma^2 + O(\gamma^4)$. That would need a remainder bound uniform in $\beta$ and $\omega$ that justifies the order of limits, and we do not have one. Every place that called it exact, proved or established now calls it formal: `proof.md` (status summary, Theorem 4 title and statement), `RESULTS.md` and the issue text.
- Citation check: we read arXiv:2407.01699v2. Its Eq. (1) is $H = 4E_C\hat N^2 - E_J\cos\hat\varphi + \dots$, so $E_C^{[8]} = e^2/(2C)$. Eqs. (17)-(18) give $\mu = \cos^2(\pi g/2)$ and $g \simeq \frac{\pi}{2e^{\gamma}}\frac{E_J}{E_C^{[8]}}$ for $E_J \ll E_C^{[8]}$. Here $E_C = (2e)^2/(2C) = 4E_C^{[8]}$. So $1-\mu = (\pi g/2)^2 + O(g^4) = \frac{\pi^4}{16}e^{-2\gamma_E}(E_J/E_C^{[8]})^2 + \dots = \pi^4e^{-2\gamma_E}(E_J/E_C)^2 + \dots$, the same coefficient, as the maintainer said. That agreement rests on the boundary-CFT identification in [8], so it is supporting evidence, not a proof. [8] is now cited in `proof.md`, `RESULTS.md` and the issue text.
- In the verifier, T4.4 checks the coefficient bookkeeping and the conversion exactly, using formal monomials in $\pi$, $e^{-\gamma_E}$, $E_J$ and $E_C$, together with the series $\cos^2x = 1 - x^2 + x^4/3 - \dots$. NC15 shows that leaving $E_C$ unconverted gives a coefficient wrong by a factor of 16.

### Other changes
- The $D_0$ asymptotics proof now uses an explicit remainder $g(R) = \int_0^\infty\frac{\cos u}{u+R}du$ with $|g(R)| \le \min(1/R, 2/R^2)$. The earlier cancellation argument was unclear.
- The verifier output is now deterministic, because the wall-clock runtime line was removed. Results: 19/19 positive checks and 15/15 negative controls, exit code 0, byte-identical on rerun, and `python3 -O` exits 2.
- Wording was softened where claims changed. Theorem 4 is no longer called "exact" criticality, the slope is no longer "established", and the issue text no longer says "5 self-contained, unconditional ... theorems" without qualification. The historical entries in `log.md` are unchanged, and a revision note has been added.
- Theorems 1-3, 5 and Theorem 4(2) are unchanged.
