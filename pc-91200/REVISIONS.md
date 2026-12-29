# PC-91200 Revisions

## Revision 2 (2026-12-28)

Answers the maintainer review on OpenRSI-Foundation/physics-commons#11403 (@Schuture, 2026-12-28).

### Point 1: credit for earlier public statements (verdict: fixed)

Sources opened: issue #8541 (body and comments) and the Zhang–Cui note `proof.md` at commit `b7a1bac0ab6ffe60979e21ea88ed498d61e191b3`.

- $\Delta(\kappa) \ge 2\kappa\delta$: stated in the "Best known result" section of issue #8541. Credited in proof.md (Section 1, the credit note before Theorem 1, the proof of Theorem 1, Source [6]), RESULTS.md and the issue text. It is no longer presented as new.
- Signed-distance transplant of the disk potential with the inner-body perimeter bound: Section 6 of the note ("the distance transplant of [2]"; the inner body at depth $s$ plus $sB$ lies in $K$), which bounds each column energy by $1/4$ and obtains $\Delta(\kappa) \ge \delta/4$. Credited before Lemma 3.1 and Theorem 1. Our addition is stated as the sharper column-energy and bathtub estimate: the exact density $\phi_0$ and the bathtub step give $\frac{2}{\pi}(1 + \frac{3}{16}\frac{\delta}{\pi}) > \frac{63}{100}$ in place of $\frac14$ at $\kappa = 0$ (certified in `P22`).
- Borell plus rotation averaging giving $\Delta'(\kappa) \ge 0$ (the basis of Theorem 4(1)): the Physics Commons review on #8541 (comment 8093703270, 2026-12-26) and Section 5 of the note. Credited in Section 1, the credit note to Theorem 4 and its proof, the proof of Theorem 1 (which uses $\Delta' \ge 0$ for $\kappa > 0$), and Source [7]. Our addition is only the slice-wise form with the isoperimetric deficit written out.

### Point 2: Theorem 3 does not settle the weak-screening sign question uniformly (verdict: weakened)

The maintainer is right. Our $O_K(\kappa^2)$ remainder depends on the ellipse, and the linear coefficient tends to zero at the disk: $0 < \Delta''(0^+) = f(8) - f(c_0(E)) \le f'(8)(8 - c_0(E))$ with $f'(8) < 1.1$ (`P21`). So the theorem gives $\Delta''(0^+) > 0$ for each fixed nondisk ellipse, but no common screening threshold as the ellipse approaches the disk. We did not find a uniform remainder of order $\delta\kappa^2$, so we state the result as pointwise:

- "This unconditionally settles the open sign question in [1, Section 2] for weak-screening ellipses" (proof.md) and "resolving the sign of the weak-screening remainder for ellipses" (issue) are withdrawn.
- New Remark 5.1 in proof.md states the scope, records that Section 22 of the note already had the comparison at sufficiently weak screening for each fixed ellipse, and says that what is added is the value and sign of $\Delta''(0^+)$.
- Theorem 3's heading, the summary, the (H2) status line and RESULTS.md now say "for each fixed nondisk ellipse"; "Eliminates the $O(\kappa|\log\kappa|)$ remainder" is replaced by the statement that our remainder depends on $K$ and the uniform remainder of the note is not improved.
- Negative controls `N15` (no uniform positive lower bound on $\Delta''(0^+)$) and `N17` (an $O_E(\kappa^2)$ remainder gives no common threshold) reject the superseded reading.

### Also corrected (not raised by the maintainer)

- Proof of Theorem 3(1): the step "$I_0(\sigma_\kappa) = O_K(\kappa^4)$, hence $\nu_\kappa = \nu_0 + O(\kappa^2)$" did not follow from the energy comparison, because the $\kappa^2$ term contains $-\frac{\kappa^2}{8\pi}E(\sigma_\kappa)$ with $E(\sigma) = -\iint|x-y|\,d\sigma\,d\sigma \ge 0$. It is replaced by a Fourier-split argument that gives $I_0(\sigma_\kappa) = O_K(\kappa^3)$ and $m_1(\nu_\kappa) = m_1(K) + O_K(\kappa)$; this is enough for both stated expansions, which are unchanged. `P23` checks the bookkeeping and `N16` rejects the withdrawn step.
- "Five unconditional theorems" and "Exact Conditional Reduction Theorem" are softened to "Theorems 1–4 and a conditional reduction".
- verify_certificate.py no longer imports `math` or `time` and prints no timing.

### Verifier

23/23 positive certificates and 17/17 negative controls (new: P21–P23, N15–N17; P12 restated pointwise). `python3 verify_certificate.py` exits 0, `python3 -O verify_certificate.py` exits 2, and check_output.txt is regenerated and byte-identical on rerun.

### Still open

- A remainder of order $\delta\kappa^2$ uniformly over ellipses (a common weak-screening threshold), as asked for in Section 22 of the note.
- (H1) on $|K|/\pi \in (\frac{3}{25}, 1)$ and (H2) for general plates.
