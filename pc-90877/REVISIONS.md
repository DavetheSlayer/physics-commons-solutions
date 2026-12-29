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

## Revision 3 (2026-12-28): answer to the second review by @Schuture

All three points were checked independently before editing. All three were correct. This revision builds on the published Revision 2 and leaves its changes in place.

### Point 1: the current-current tail in Theorem 1(3)
**Verdict: correct. Weakened to a conditional statement, with the missing step added.**

- The check: the published proof only showed that *if* $C(\tau) = \lim_{\beta\to\infty}\langle j(\tau)j(0)\rangle_\beta$ exists, is nonnegative and behaves as $A/\tau^2$, then $\mu_+ = 0$ gives $A = \alpha/(2\pi^2)$. It also silently took $\beta \to \infty$ inside the $\tau$ integral. That interchange needs a bound: correlation mass escaping to $\tau \sim \beta$ vanishes pointwise but can still contribute to $\Sigma_\beta(\omega_n)$.
- The change: Theorem 1(3) now lists the hypotheses (T1) existence of $C(\tau)$, (T2) $\tau^2C(\tau) \to A$, (T3) a uniform bound $|C_\beta(\tau)| \le B/\tau^2$ for $\tau_0 \le \tau \le \beta/2$, and alternatively (T3') $C_\beta \ge 0$. The new proof folds $\tau \to \beta - \tau$, applies dominated convergence in $\beta$ under (T3), and dominated convergence in $s = \omega\tau$ as $\omega \downarrow 0$. Under (T1)-(T3), $\mu_- = \mu_+ = 1 - 2\pi^2A/\alpha$, so $\mu_+ = 0$ if and only if $A = \alpha/(2\pi^2)$. Under (T1), (T2), (T3'), Fatou's lemma gives only $A \le \alpha/(2\pi^2)$. None of these hypotheses is proved for the RSJ measure, and this is said wherever the claim appears (`proof.md` status note, Theorem 1 title and statement, `RESULTS.md` and the issue text).
- Verifier: T1.5 checks the Fejér identity $\int_0^\pi(1-\cos 2nx)\sin^{-2}x\,dx = 2n\pi$ (as an identity of Laurent polynomials, $n = 1, \dots, 8$), the folding symmetry, the exact value $\Sigma_\beta(\omega_n) = \pi A\omega_n$ for the conformal witness $A(\pi/\beta)^2/\sin^2(\pi\tau/\beta)$, and the ratio $2\pi^2A/\alpha$. NC16 shows that without (T3) an escaping-mass term adds a fixed amount $h/2$ to $\Sigma_\beta$ while tending to 0 pointwise.

### Point 2: non-commutativity of the limits in Theorem 3(3)
**Verdict: correct. Withdrawn.**

- The check: the argument compared $\Sigma_\beta(0) = 0$ with $\lim\Sigma_\beta/K_n = 1$. But $K(0) = 0$, and $0 \le \Sigma_\beta(\omega_n) \le K_n$, so $\Sigma \to 0$ in either order. Nothing about the order of limits follows.
- The change: the claim is removed from Theorem 3(3), its proof, the Theorem 3 title in `proof.md` and `RESULTS.md`, and the issue text. We did not find a correctly defined replacement quantity with a proof, so no replacement is claimed.
- Verifier: T3.5 checks on an exact harmonic witness ($\Sigma = KE_J/(K+E_J)$) that $\Sigma \le K \to 0$ while $\Sigma/K \to 1$. NC17 rejects the withdrawn inference.

### Point 3: credit for Theorem 2
**Verdict: correct. Credit added, and what is new is identified.**

- The check: we read the problem statement #7215. It states that by rescaling time $\mu_\pm$ depend only on $\alpha$ and $E_J/E_C$; its "Remark: monotonicity" gives the Ginibre monotonicity of $\langle|\varphi_n|^2\rangle_\beta$ in $E_J$, $\alpha$ and $E_C$ with the same discretize-and-confine sketch as our proof, and concludes that the superconducting region is bounded by a nonincreasing curve with no reentrance; its "Milestones" paragraph states that Ginibre's inequality applied to the integer-charge expansion gives the persistence of $\mu_- = 1$ at every smaller $\alpha$.
- The change: Theorem 2 now has a credit note in `proof.md`, and `RESULTS.md` and the issue text credit #7215. "Complete" is dropped from the title. What Theorem 2 adds: (i) the written-out charge-space covariance inequality via the Bessel-product factorization (the problem statement asserts the charge-space consequence in one sentence), with the monotonicity of $\Sigma_\beta$ under any pointwise increase of the kernel; (ii) the quantitative comparison bound $1 - \mu_\pm(\alpha_1,\gamma) \le (\alpha_2/\alpha_1)(1 - \mu_\pm(\alpha_2,\gamma))$, i.e. $\alpha(1-\mu_\pm)$ is nondecreasing, which does not follow from phase-space monotonicity alone (that gives $\mu_\pm/\alpha$ nonincreasing).
- Correction found while checking: the published Theorem 2(4) inferred the upward-closedness of the superconducting region from the comparison bound, which only gives $\mu_+(\alpha_2) \le 1 - \alpha_1/\alpha_2$. The proof now derives it from phase-space monotonicity, $\mu(\alpha_2) \le (\alpha_2/\alpha_1)\mu(\alpha_1)$, as in the problem statement. The statement of Theorem 2 is unchanged. T2.5 checks both steps on an exact harmonic witness, and NC18 rejects the old inference.

### Other changes
- Verifier: 22/22 positive checks and 18/18 negative controls, exit code 0, byte-identical on rerun, and `python3 -O` exits 2.
- Theorems 4 and 5 and the rest of Theorems 1-3 are unchanged.
