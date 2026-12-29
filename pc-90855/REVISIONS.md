# Revision 2 of PC-90855 (answer to the review on issue #8138)

## Point 1: Theorem 6 (withdrawn)
The maintainer is right. For $a_0 = \cos x_1\cos x_2$, $u_0 = 2b_0$ (Theorem 2(4), $\Lambda = 2$): $S^{b_0}_{11} = \sin x_1\sin x_2$, $S^{b_0}_{12} = 0$, so the four weights in $\sigma_\eta$ are $8, 2, 3 + 3\sqrt2, 1 + \sqrt2$ times $e^{-2\eta t}$ and $\sigma_\eta(t) = 2e^{-2\eta t}$. Then $\int_0^{\eta^{-\varepsilon}}\sigma_\eta \sim 2\eta^{-\varepsilon}$, so the hypothesis of old 6(3) fails for every $\varepsilon \in (0,1)$, and the logarithmic condition of old 6(1) holds although $D_\eta(\eta^{-\varepsilon}) \to 0$. Theorem 6 is withdrawn; "exact conditional reduction" and "necessary and sufficient" are removed everywhere. Theorem 4(1) (a necessary condition) is unchanged. Verifier: P17 (exact strain computation, the four weights in $\mathbb{Q}(\sqrt2)$, growth of the strain integral against $\ln(1/\eta)$ at $\varepsilon = 1/2$, $\eta = 4^{-m}$, and vanishing heat loss), Neg 14 (old Theorem 6 rejected).

## Point 2: headline claims relative to the Remarks of #7071 (fixed)
New Section 0.1 of `proof.md` (also `RESULTS.md`, `README.md` and the issue): the $7/12$ ceiling is Remark 3's floor $\frac12\|a_0\|^2$; the $b_0 = 0$ and $u_0 = \pm b_0$ cases are Remark 2; short-time no-loss follows from Remark 1 with local existence of smooth ideal solutions, so Theorem 3(3) adds an explicit time $T_3$ and bounds and does not prove Milestone 3. "Unconditional" labels are replaced by "Proved".

## Point 3: dissipation coefficient in Theorem 3(3) (fixed)
Averaging $\frac{d}{dt}Z^\pm + \eta\|\Delta^2 z^\pm\|^2 \le \dots$ gives the coefficient $\eta$, since $\frac12(\|\Delta^2 z^+\|^2 + \|\Delta^2 z^-\|^2) = \|\Delta^2 u\|^2 + \|\Delta^2 b\|^2$. The statement and the proof now carry $\eta$; later bounds never used this term. Verifier: P18 (on the Alfvenic mode $u = b = c(\sin x_2, 0)$ the linear part $dZ/dt + \eta\cdot$diss vanishes exactly), Neg 13 (the $2\eta$ version fails for $c = 0.001$, $\eta = 1$).

## Other
Verifier timing line removed (deterministic output); 18 positive checks, 14/14 negative controls; `python3 -O` exits 2.
