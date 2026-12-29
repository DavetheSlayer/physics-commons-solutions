# REVISIONS -- PC-91237

## Revision 2 (2026-12-29)

Response to the maintainer review on [issue #12302](https://github.com/OpenRSI-Foundation/physics-commons/issues/12302#issuecomment-8178554786).

1. **Lipschitz constant: fixed.** The substitution in Theorem 1(2) gives $L_K = 3\pi\sqrt{3}\,2^{-5/3}\Gamma(2/3) \in [6.96260226, 6.96260227] < 697/100$. The former factor $2^{-7/3}$ and the bound $439/100$ are superseded. The Theorem 4(2) certificate for $K<0$ on $[3,5.5]$ was rebuilt with the corrected constant: 20 cells of width $1/100$ on $[3,3.2]$, 72 of width $1/40$ on $[3.2,5]$, and 50 of width $1/100$ on $[5,5.5]$, 142 cells in total. The verifier records that the two former cells $[5.10,5.15]$ and $[5.15,5.20]$ fail with the corrected constant.
2. **First zeros: fixed.** Six interval cells certify $K'(d)<0$ on $(0,2.93]$, so $K(d)\ge K(2.93)>0$ on $[0,2.93]$. Four interval cells certify $\Delta K<0$ on $[2.10,2.12]$, completing the existing certificate on $(0,2.10]$. Both first-zero claims are therefore retained, now with proofs that there is no earlier zero.
3. **Attribution and earlier work: fixed.** The description of $L_0=21/20$ as the first explicit rim-only threshold was removed. The package now states that [the proposers' proof](https://github.com/DelicateNorman/scintillation-rim-weight/blob/95eba9db5784f36385bf676315dfac90bf6d1330/proof.md), section 7, already shows that $L\le 1/1000$ suffices, and that this package improves that threshold to $1.05$. It credits section 4 of that proof for the Kummer form and section 8 for the norm-based gap criterion, and section 7 for the earlier bound on individual gap widths. It cites [#11758](https://github.com/OpenRSI-Foundation/physics-commons/issues/11758), the earlier accepted submission proving that $\sup_{L>0}N(L)$ is finite, wherever the package previously said the question remains open.

Verification: 209/209 exact checks and 14/14 negative controls (formerly 141 and 6).
