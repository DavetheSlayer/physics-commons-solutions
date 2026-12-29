# Revisions — PC-90863 (issue #8027)

## Revision 2 (2026-12-28) — response to @Schuture

Point-by-point record. Verdicts: **fixed** (corrected as requested), **weakened** (claim narrowed or withdrawn). No point is disputed.

### Point 1 — sharpness claims (Theorem 2(4), Theorem 3(3); issue, RESULTS.md, checks P6, N7): **fixed**
- *Single ball.* Re-derived exactly: for independent uniform $X, Y$ in the unit ball, $\mathbb{P}(|X-Y| < s) = s^3 - \frac{9}{16}s^4 + \frac{1}{32}s^6$ (from the lens volume $\frac{\pi}{12}(4+w)(2-w)^2$, checked against an independent two-cap formula), so $\mathbb{P}(|X-Y| < 1) = \frac{15}{32}$. For $\varrho = V\mathbf{1}_{B_r}$, $V = \frac{3L^3}{4\pi r^3}$, this gives $\mathcal{C} = \frac{15}{32}V$, while the right side of (3.5) is $V$ for every $q$. So (3.5) is not attained by that ball; Revision 1's check P6 had only checked exponent bookkeeping.
- *New statement of (3.5).* The $r$-scaling is optimal; equality holds at $q = 1$ (ball of radius $r/2$: all pairs closer than $r$) and $q = 2$ ($\varrho \equiv 1$); the constant is optimal within a factor $\frac{32}{15}$ for every $q$; optimality for $1 < q < 2$ is not claimed. The word "sharp" is removed from the theorem title, the issue and RESULTS.md.
- *Kinetic constant.* Re-derived: $f = F\mathbf{1}_{|p|<P}$ gives $\varrho = AP^3$, $B = \frac{3}{5}AP^5$, hence $\varrho^5 = \frac{125}{27}A^2B^3$, and $\frac{3125}{108} / \frac{125}{27} = \frac{25}{4}$. Proved optimality by the bathtub argument ($\int(|p|^2 - P^2)(f - f_*)\,dp \ge 0$). Theorem 3(3) now uses the optimal constant: $\varrho^{5/3} \le \frac{5}{3}A^{2/3}B$, global constant $\frac{16000\pi^2}{243}$ (was $\frac{100000\pi^2}{243}$).
- *Checks.* P6 now computes the pair probability and the equality cases; P9 checks the extremal, the bathtub inequality on six step profiles, and the ratio $\frac{25}{4}$; N7 now rejects $\frac{124}{27}$ (below the optimum); new N13 rejects sharpness of $\frac{3125}{108}$; new N14 rejects attainment of (3.5) by the radius-$r$ ball.

### Point 2 — four corrections: **2(a) weakened; 2(b), 2(c), 2(d) fixed**
- *(a) Theorem 3(3).* (4.5) is now stated as an upper bound $O(r^{-3/5})$, not $\mathcal{C} \propto r^{-3/5}$. Added: at fixed $\sigma > 0$ each realization has $\|\varrho(t)\|_{L^\infty} \le \frac{4\pi}{3}\|f(t_i)\|_\infty P(t)^3 < \infty$ (compact momentum support, Rein–Rendall), so $\mathcal{C}[\varrho(t)](r) \le \|\varrho(t)\|_{L^\infty}$ and the realization-wise exponent is $0$ for every $n > -3$. The claim that the bound forbids the stable-clustering slope exactly on $n \in (-\frac{5}{2}, 0]$, and the "threshold $n = -\frac{5}{2}$", are withdrawn (new P16, N9 rewritten, new N15).
- *(b) Slab density.* Theorem 2(1), the issue and RESULTS.md now say the slab shows only that the functional $\mathcal{C}[\varrho]$ can be below $1$; whether $C_n(r) \ge 1$ for the Gaussian ensemble is left open (N3 relabelled).
- *(c) Theorem 4(3).* $h = 1$ is stable clustering, $\Delta_{\mathrm{NL}}^2 \propto (\Delta_{\mathrm{L}}^2)^{3/2}$; $h = \frac{2}{3}$ (exponent $\frac{3(3+n)}{6+n}$) corresponds to $\Delta_{\mathrm{NL}}^2 \propto \Delta_{\mathrm{L}}^2$, the relation Smith et al. prefer (arXiv:astro-ph/0207664, Sec. 7, conclusion (3)). Added the general correspondence $\beta = \frac{3}{2}h$ with their eq. (43), $\gamma = \frac{3\beta(n+3)}{3+\beta(n+3)}$ (new P17, N16).
- *(d) Proof of (2.4).* The explicit prefactor $\frac{5+n}{3+n}$ is removed; the display now reads $-3 + \frac{\ln C(u)}{\ln(1/u)}\cdot\frac{\ln(1/u)}{\ln a} + o(1)$ (P17, new N17). The statement (2.4) was already correct.

### Point 3 — separate known from new and cite: **fixed**
- New Section 0.1 of proof.md, a "Known results" paragraph in the issue claim, and a "Known results" section in RESULTS.md.
- Problem statement #7208 (read in full via the GitHub API): self-similarity and mass equivalence (remark "What the exponent means"), the positive lower bound, monotonicity of $r^3C_n$, finiteness dichotomy and exponent range $[0,3]$ ("Elementary bounds"); also the fold/cusp logarithmic growth and the Ginat et al. collapse map (remark "The order of limits is essential"). Theorem 1 is now presented as a written-out verification; Theorem 2 adds explicit constants.
- Virial ratio: arXiv:astro-ph/9705224 opened; eq. (5) reads $K = \frac{4}{7+n}|W|$ "in the limit of self-similar clustering", citing Peebles (1980) eq. [74.6] and Davis & Peebles (1983) eq. [33]; eq. (4) is the Layzer–Irvine equation (Peebles 1980 eq. [24.7]). The issue now states that Theorem 3(2) assumes finite power-law energies and is not unconditional for every $n > -3$.
- Pair conservation: arXiv:1707.01835 (JCAP 02 (2018) 051) opened (arXiv v1). Section 3 derives the two-point relation "without the usual assumption of stable cluster[ing]"; for constant $h$ it gives $\gamma = \frac{hd(n+d)}{h(n+d)+2}$. In the arXiv v1 PDF this is eq. (13), the fifth equation of Section 3 (eqs. (9)–(13)); it is eq. (3.5) in the journal's section numbering, as the maintainer cites. Our (5.4) is the $d = 3$ case for variable $h(u)$.

### Title
The current title contains "Layzer-Irvine/warm-matter ceilings"; the warm-matter "ceiling" claim is withdrawn, and the problem statement already contains the scaling and dichotomy. Proposed title in `title_new.txt` (not applied).

### Verifier
17/17 positive checks, 17/17 negative controls; exit 0; byte-identical rerun of `check_output.txt`; `python3 -O` exits 2. Timing output removed.

## Revision 3 (2026-12-28) — response to the second review by @Schuture (2026-12-29T04:52Z)

Point-by-point record. The Revision 2 answers above stand; only the two new points are addressed here. Verdicts: Point 1 **weakened** (false claim withdrawn, replaced by a correct criterion), Point 2 **fixed** (credit). No point is disputed.

### Point 1 — oscillatory infall in Theorem 4(3): **weakened**
- *The claim was false.* Revision 2 said that any oscillatory $h(u)$ with logarithmic average $1$ gives an exponent strictly below $\gamma_{\mathrm{sc}}(n)$. For the maintainer's $h(u) = 1 + \frac{\sin(\ln(1/u))}{2(1+\ln(1/u))}$, with $L = \ln(1/u)$, we have $|h-1| \le \frac{1}{2(1+L)}$ and, by integration by parts, $|\int_0^T \frac{\sin L}{1+L}dL| \le 2$, so the logarithmic average of $h$ is $1 + O(1/T)$; since $h \to 1$, the sandwich (5.6) on $(0, e^{-L_0})$ with $h_\pm = 1 \pm \frac{1}{2(1+L_0)}$ shows the exponent is exactly $\frac{3(3+n)}{5+n}$. Jensen alone gives only $\le$, not $<$. The sentence is withdrawn (proof.md Theorem 4(3), Remark 4.1; issue Claim item 4; RESULTS.md).
- *Replacement.* Exact identity (5.7): with $m = 3+n$, $\gamma(n,h) = \gamma_{\mathrm{sc}}(n) + \frac{6m}{(5+n)^2}(h-1) - \frac{6m^2(h-1)^2}{(5+n)^2(2+mh)}$ for $h > -\frac{2}{3+n}$. Averaging it with (5.5) gives criterion (5.8): if $-\alpha < h_- \le h \le h_+$ (as in (5.6)), the logarithmic average of $h$ tends to $1$, and $\delta = \liminf$ of the logarithmic average of $(h-1)^2$ is positive, then the upper exponent is at most $\gamma_{\mathrm{sc}}(n) - \frac{6m^2\delta}{(5+n)^2(2+mh_+)}$. These are the hypotheses the maintainer suggested; the explicit constant is ours. In the maintainer's example the logarithmic average of $(h-1)^2$ is at most $\frac{1}{4\ln(1/r)} \to 0$, consistent with no deficit.
- *Checks.* P12 (unchanged) still checks the sandwich and the equal-weight two-value case. New P18 checks (5.7) exactly on 12 spectral indices and 8 values of $h$, and (5.8) for $h = 1 \pm \varepsilon$ blocks. New P19 checks the rational bounds used for the maintainer's example. New N18 rejects the Revision 2 statement with an exactly computed oscillating $h$ ($1 \pm \frac{1}{k+1}$ on unit logarithmic blocks: average exactly $1$, infinitely many sign changes, mean deficit $\le B/(2K) \to 0$).

### Point 2 — credit for the power-law cusp exponent and the constant-$h$ relation: **fixed**
- Opened arXiv:astro-ph/9906375 (T. Yano, N. Gouda, 1999) and checked: eq. (2) is the stable-clustering slope $\frac{3(3+n)}{5+n}$; eq. (3) is $\gamma = \frac{3h(3+n)}{2+h(3+n)}$ for constant $h$ without the stability assumption (repeated as eq. (12), attributed to Padmanabhan 1996 and Yano & Gouda 1997); eq. (6) gives $\gamma' = 2\epsilon - 3$, crediting McClelland & Silk 1977, Sheth & Jain 1997 and Padmanabhan & Engineer 1998; eqs. (13)–(16) give the range $\frac{3}{2} < \epsilon < 3$, the correlation integral and $\gamma = 2\epsilon - 3$; the text after eq. (6) and Section 3 note that no single power law arises for $\epsilon < \frac{3}{2}$.
- The exponent $2\alpha - 3$ for $\alpha \in (\frac{3}{2}, 3)$ and the critical slope $\alpha_{\mathrm{sc}}(n) = \frac{3(4+n)}{5+n}$ (which follows from their eqs. (2) and (16)) are removed from the "Added here" lists in proof.md (Section 0.1 and the Theorem 5 credit), RESULTS.md and the issue, and credited. What stays listed as added for Theorem 5(2) is only the explicit prompt-cusp coefficient $\frac{3}{4}$ and the explicit $L^2$ constant $\frac{(3-\alpha)^2}{3(3-2\alpha)}$ for $\alpha < \frac{3}{2}$ in our unit-ball normalization.
- Their eq. (3) is now credited wherever the constant-$h$ relation is attributed to arXiv:1707.01835 (proof.md Section 0.1 and the Theorem 4 credit, RESULTS.md, issue), noting that it is earlier.
- *Checks.* New P20 checks that their eq. (3) equals our (5.4) and Munshi's eq. (3.5) at $d = 3$, and that their eqs. (2) and (16) give $\alpha_{\mathrm{sc}}(n)$. New N19 rejects extending $\gamma = 2\alpha - 3$ below $\alpha = \frac{3}{2}$ (it would give a negative exponent, while $C_\alpha$ tends to $\|\varrho_\alpha\|^2_{L^2(\mu)} \ge 1$).

### Verifier (Revision 3)
`verify_certificate.py`: 20/20 positive checks, 19/19 negative controls, exit 0; `check_output.txt` regenerated and byte-identical on rerun; `python3 -O` exits 2.

### Title
No change proposed. The current title names neither the withdrawn claim nor the cusp exponent, and already ends with "(known results credited)".
