# PC-90894 Revision 2 (2026-12-28): point-by-point record

Review: @Schuture on OpenRSI-Foundation/physics-commons#8592 (2026-12-26). All three points are accepted; nothing is disputed.

## Point 1: withdraw the novelty claim for Theorem 1 and cite Ferone-Nitsch-Trombetti. Verdict: weakened

**Check.** arXiv:1307.3788v2 (Ferone, Nitsch, Trombetti) was opened. Theorem 1.1 proves $\lambda(\Omega) \le \lambda(\Omega^\sharp)$ for the Steklov-type eigenvalue of the embedding $H^1(\Omega) \hookrightarrow L^2(\partial\Omega)$ when, up to translation, $\Omega$ lies between the inner and outer $\delta$-parallel sets of the ball $\Omega^\sharp$, with equality only for balls. Corollary 1.1 is the Robin consequence: for a given $\alpha < 0$, $\lambda_R(\Omega) \le \lambda_R(\Omega^\sharp)$ under the same closeness condition, with $\delta$ depending on $\mathcal{L}^n(\Omega)$, $n$ and $\alpha$, in every dimension $n \ge 2$. This is local maximality for every negative parameter in every dimension, in a Hausdorff-type neighbourhood that is stronger than our smooth perturbations. Our proof of Theorem 1 computes the second shape variation only and has no uniform estimate of the remainder, so it does not by itself give strict local maximality.

**Change.** Theorem 1 is renamed "Second Shape Variation of $B_1$ and Its Explicit Negativity" in proof.md, RESULTS.md and the issue claim. The novelty claim for local maximality is withdrawn and credited to [9, Theorem 1.1 and Corollary 1.1]. We also make no priority claim for the second-variation computation itself; what is kept as our addition is the closed form of $S_\ell(d, k)$ and the explicit bounds $S_\ell < -\beta$ ($d \ge 3$) and $S_\ell < -\beta/6$ ($d = 2$). The old Theorem 5 bullet "bounded away from $B_1$ by Theorem 1" now cites [9, Corollary 1.1].

**Checks.** New negative control `NEG-15`: the exact toy functional $J(x) = -\sum x_n^2 + \sum n^4 x_n^4$ has Hessian $-2$ at $0$, yet every sup-norm ball around $0$ contains a point $t e_n$ with $J > 0$; this rejects the inference "uniformly negative second variation implies a strict local maximum". `POS-13` is reworded to "second variation $S_\ell < 0$ (second order only)".

## Point 2: attribute the other published results and say what is added. Verdict: fixed

**Check.**
- arXiv:1905.07658v1 (Laugesen), Theorem 3.1(ii): "If $\alpha < 0$ then $\lambda_1(\mathcal{B};\alpha)$ is negative and is maximal for the cube and only the cube, among rectangular boxes $\mathcal{B}$ of given volume." This is the first inequality in our Theorem 3(1).
- arXiv:1407.3087v1 (Pankrashkin, Popoff): Theorem 1 gives $E_j = -\alpha^2 - (\nu-1)H_{\max}\alpha + O(\alpha^{2/3})$ for $C^3$ domains; Theorem 2 gives $H_{\max}(\Omega) \ge (\mathrm{Vol}\,B_\nu/\mathrm{Vol}\,\Omega)^{1/\nu}$ for bounded star-shaped $C^2$ domains, with equality only for balls, proved with the same Minkowski formula as ours; Corollary 3 is the large-coupling statement for star-shaped domains. This is all of our Theorem 3(3). Our proof had also cited Freitas-Krejčiřík for the asymptotics and assumed only $C^2$ smoothness, where [11, Theorem 1] needs $C^3$.
- arXiv:1810.07461v1 (Freitas, Laugesen), Section 1: "In three dimensions the transition from the ball to a shell of unit volume is expected to occur at $\alpha_3^* \approx -6.3757$", and the planar value $\alpha_2^* \approx -7.2875$ (unit area) from Antunes-Freitas-Krejčiřík. Rescaling to volume $|B_1|$ multiplies the parameter by $(3/(4\pi))^{1/3}$ (resp. $1/\sqrt{\pi}$): $\beta \approx 3.9552$ and $\beta \approx 4.1115$, matching our Theorem 4 and the planar $\beta_c(2)$.

**Change.**
- Theorem 3(1): the first inequality is credited to [10, Theorem 3.1(ii)]; our addition is stated as the comparison $\lambda_1^{-\beta}(Q_{\mathrm{cube}}) < \lambda_1^{-\beta}(B_1)$ for all $\beta > 0$ and $d \ge 2$. Our log-convexity proof of the first inequality is kept but described as a different proof of a known statement.
- Theorem 3(3): credited in full to [11, Theorems 1 and 2 and Corollary 3]; we state that we add nothing; the citation for the asymptotics and the smoothness hypothesis ($C^3$) are corrected.
- Theorem 4: the crossing value and the 2D-to-3D drop are credited to the numerics reported in [12, Section 1]; only the certified bound $\beta_c(3) < 3.9553$ and the elementary functional $F_3$ are claimed. The numerical value $3.955153\ldots$ is now called the shell-ball crossing value, not $\beta_c(3)$, since equality of the two is not proved.

**Checks.** New positive checks `POS-23` (the rescaled 3D value lies in $(3.9549, 3.9553)$, using $333/106 < \pi < 355/113$) and `POS-24` (the rescaled planar value lies in $(4.1114, 4.1117)$). `POS-20` and `NEG-11` now say that $\beta_c(2) > 4.1115$ is quoted from Dai-Sun-Zhang, not certified.

## Point 3: remove or repair two unsupported claims. Verdict: weakened

**(a) The "if and only if" in Theorem 5.** Accepted: the second branch ("a trial function achieves Rayleigh quotient $\le -k^2$") is met by the ground state of $\Omega$ whenever the conjecture holds, so the statement is a restatement, not a reduction. In addition, the displayed bound of old Theorem 5(2) in terms of the deficit functional $\mathcal{D}_{\mathrm{curv}}$ had no proof in proof.md. Both are withdrawn. Theorem 5 is replaced by **Proposition 5 (Excluded regions)**, which only collects regions excluded by cited results and by Theorems 2 and 3; the word "compact" for the window and the undefined $\beta_0(d)$ are removed. New negative control `NEG-16` checks exactly that the Robin eigenfunction $\cosh(\kappa(x - L/2))$ on $(0, L)$ has Rayleigh quotient $-\kappa^2$ ($\kappa = 3$, $L = 8/5$), i.e. the eigenfunction meets the trial-function branch.

**(b) Failure of the shell comparison above the threshold in all dimensions.** Accepted: Theorem 2(3) proves failure only where $q_d(k) > 0$, and Part 1 proves root uniqueness (and $q_3 > 0$ above the root) only for $d = 3$. For $d = 2, 4, 5$, `POS-01`, `POS-03`, `POS-04` certify only a sign change of $q_d$. The statement is now: failure wherever $q_d(k) > 0$; in $d = 3$ this is every $\beta > \beta_{\mathrm{dist}}(3)$; for other $d$ failure is claimed only at those $k$ where $q_d(k) > 0$ is known (for example `NEG-02`--`NEG-04`). The issue claim's "parallel coordinates necessarily fail above $\beta_{\mathrm{dist}}(d)$ in every $d \ge 2$" and the RESULTS.md "Sharpness: for every $d \ge 2$ and every $\beta > \beta_{\mathrm{dist}}(d)$" are removed.

## Other changes found during the hostile pass

- The verifier imported `time` and printed a runtime line (so reruns differed), and `iv_sqrt` imported `math` for `math.isqrt`. Both removed; `iv_sqrt` now uses an exact integer Newton square root, which gives the same values. The verifier now imports only `sys` and `fractions`.
- "Unconditional", "sharp" (where it meant only the limit of the method), "exact conditional reduction" and "compact window" wording removed from proof.md, RESULTS.md and the issue claim.
- Proposed new title in title_new.txt (removes "local maximality" and "global" for results that are credited elsewhere).

## Verifier

24/24 positive checks and 16/16 negative controls pass (40 total), exit code 0; `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt` rerun is byte-identical; `python3 -O verify_certificate.py` exits 2.

## Sources opened in Revision 2

9. V. Ferone, C. Nitsch, C. Trombetti, arXiv:1307.3788v2, https://arxiv.org/abs/1307.3788 (Theorem 1.1, Corollary 1.1).
10. R. S. Laugesen, arXiv:1905.07658v1, https://arxiv.org/abs/1905.07658 (Theorem 3.1(ii)).
11. K. Pankrashkin, N. Popoff, arXiv:1407.3087v1, https://arxiv.org/abs/1407.3087 (Theorems 1 and 2, Corollary 3).
12. P. Freitas, R. S. Laugesen, arXiv:1810.07461v1, https://arxiv.org/abs/1810.07461 (Section 1).
