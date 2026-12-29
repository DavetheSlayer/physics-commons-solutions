# Revision 2 of PC-90855 (answer to the review on issue #8138)

## Point 1: Theorem 6 (withdrawn)
The maintainer is right. For $a_0 = \cos x_1\cos x_2$, $u_0 = 2b_0$ (Theorem 2(4), $\Lambda = 2$): $S^{b_0}_{11} = \sin x_1\sin x_2$, $S^{b_0}_{12} = 0$, so the four weights in $\sigma_\eta$ are $8, 2, 3 + 3\sqrt2, 1 + \sqrt2$ times $e^{-2\eta t}$ and $\sigma_\eta(t) = 2e^{-2\eta t}$. Then $\int_0^{\eta^{-\varepsilon}}\sigma_\eta \sim 2\eta^{-\varepsilon}$, so the hypothesis of old 6(3) fails for every $\varepsilon \in (0,1)$, and the logarithmic condition of old 6(1) holds although $D_\eta(\eta^{-\varepsilon}) \to 0$. Theorem 6 is withdrawn; "exact conditional reduction" and "necessary and sufficient" are removed everywhere. Theorem 4(1) (a necessary condition) is unchanged. Verifier: P17 (exact strain computation, the four weights in $\mathbb{Q}(\sqrt2)$, growth of the strain integral against $\ln(1/\eta)$ at $\varepsilon = 1/2$, $\eta = 4^{-m}$, and vanishing heat loss), Neg 14 (old Theorem 6 rejected).

## Point 2: headline claims relative to the Remarks of #7071 (fixed)
New Section 0.1 of `proof.md` (also `RESULTS.md`, `README.md` and the issue): the $7/12$ ceiling is Remark 3's floor $\frac12\|a_0\|^2$; the $b_0 = 0$ and $u_0 = \pm b_0$ cases are Remark 2; short-time no-loss follows from Remark 1 with local existence of smooth ideal solutions, so Theorem 3(3) adds an explicit time $T_3$ and bounds and does not prove Milestone 3. "Unconditional" labels are replaced by "Proved".

## Point 3: dissipation coefficient in Theorem 3(3) (fixed)
Averaging $\frac{d}{dt}Z^\pm + \eta\|\Delta^2 z^\pm\|^2 \le \dots$ gives the coefficient $\eta$, since $\frac12(\|\Delta^2 z^+\|^2 + \|\Delta^2 z^-\|^2) = \|\Delta^2 u\|^2 + \|\Delta^2 b\|^2$. The statement and the proof now carry $\eta$; later bounds never used this term. Verifier: P18 (on the Alfvenic mode $u = b = c(\sin x_2, 0)$ the linear part $dZ/dt + \eta\cdot$diss vanishes exactly), Neg 13 (the $2\eta$ version fails for $c = 0.001$, $\eta = 1$).

## Other
Verifier timing line removed (deterministic output); 18 positive checks, 14/14 negative controls; `python3 -O` exits 2.

# Revision 3 of PC-90855 (answer to the second review on issue #8138)

## Point 1: remaining credit for Theorems 1 and 3 (fixed)
- **Theorem 1(2).** Remark 3 of #7071 states $|\int f(a(T)) - \int f(a_0)| \le 2\eta T E(0)\max_{|s| \le \max|a_0|}|f''(s)|$. With $f(s) = |s|^p$, $f''(s) = p(p-1)|s|^{p-2}$, this is exactly our bound $2p(p-1)\|a_0\|_{L^\infty}^{p-2}E(0)\eta T$. Theorem 1(2) is now credited to Remark 3; the exact-integral form of the loss is the same computation.
- **Theorem 1(3).** The $\|a_0\|^2$ entry, at every finite $\eta$, is Remark 3 with $f(s) = s^2$ plus the Poincaré inequality. The Section 0.1 sentence that listed "the explicit finite-$\eta$ form of the ceilings" as going beyond the Remarks is removed. What remains new is the Ladyzhenskaya entry (Lemma 1 with $C_L = 7/9$, combined with Remark 3 for $f(s) = s^4$).
- **Theorem 1(1).** The lower bound $D_\eta(T) \ge E(0)(1 - e^{-2\eta T})$ is the "Best known result" of #7071 ($E(t) \le E(0)e^{-2\eta t}$) and is credited there.
- **Theorem 3(1).** The vorticity and current-density equations are classical; we cite C. Cao and J. Wu, arXiv:0901.2908, Eqs. (16)--(17) (opened; stated there with anisotropic dissipation, the nonlinear terms coincide with ours), after which the same $L^2$ computation is carried out. Our addition is only the strain-determinant form $Q(z^-, z^+)$ of the source term, used in Theorem 4.
- Updated: `proof.md` (Section 0.1, statements of Theorems 1 and 3, proof of Theorem 3(1)), `README.md`, `RESULTS.md`, the issue text. The "unconditional" label in the title of Theorem 1 is removed.
- Verifier: P19 (Remark 3 with $f = |s|^p$ gives the Theorem 1(2) constant for $p = 2, \dots, 8$; its $p = 2$, $p = 4$ cases give the Theorem 1(3) terms; the Theorem 1(1) bound is the Best-known statement), P20 (our current-equation source equals Cao--Wu Eq. (17), checked on all 16 pairs of basis gradient matrices, which suffices by bilinearity), Neg 15 (the finite-$\eta$ $p = 2$ floor is not better than Remark 3 + Poincaré), Neg 16 (the Theorem 1(2) constant is not smaller than Remark 3's), Neg 17 (the opposite-sign source does not match Eq. (17)).

## Other
20 positive checks, 17/17 negative controls; `python3 -O` exits 2; `check_output.txt` regenerated and byte-identical on rerun.
