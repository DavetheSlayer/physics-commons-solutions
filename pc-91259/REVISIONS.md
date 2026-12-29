# Revisions for PC-91259 (Issue #12125)

## Revision 2 — 2026-12-28

Response to the maintainer review: https://github.com/OpenRSI-Foundation/physics-commons/issues/12125#issuecomment-8176100028

### 1. Theorem 3(4): fixed

The previous proof chose $\epsilon = P^{-1/4}$ and $\delta = \sqrt{65/(14P)}$ and called the entire error $O(P^{1/4})$. This was incorrect. The radial term is $14(14/65)^{1/4}(1 + P^{1/4})P^{1/4}$, which has order $\sqrt{P}$. That estimate, divided by $\sqrt{P}$, tends to $2\sqrt{910} + 14(14/65)^{1/4}$, between $69.86$ and $69.88$.

Following the maintainer's suggestion, the proof now uses $\epsilon = P^{-1/8}$ with the same $\delta$. The remainder is uniformly $O(P^{3/8})$, so
$$
\limsup_{P\to\infty} M(P)/\sqrt{P} \le 2\sqrt{910} < 60.34 < 61.
$$
The preceding constants in the proof of Theorem 3(4) were rechecked against the baseline construction, and the weighted Young inequality is written out explicitly. The adaptive cutoff construction is credited to the baseline analysis of Xinglang Zhang and Zhiqing Cui; Theorem 3(3)-(4) supply explicit constants for it. Theorem 1(4), which uses only the existence of some uniform $\sqrt{P}$ bound, remains valid.

### 2. Theorem 4(2)-(3): weakened

This revision does not supply a derivation from the exterior PDE to either boundary-layer quantity. Theorem 4(2)-(3) now state only certified inequalities and limits for the formal model functionals $C_{\mathrm{var}}$ and $C_{\mathrm{T1}} = \frac{2}{\sqrt{\pi}}\sqrt{A_{\mathrm{open}} + A_{\mathrm{div}}}$. The geometric formulas of Theorem 4(1) are unchanged.

Withdrawn: the interpretation of Theorem 4(2) as eddy-dominance for the exterior problem, the description of Theorem 4(3) as an obstruction for the outer-domain maximum principle or the exterior PDE, and the conclusion that any sharp all-mode upper bound must retain the closed-eddy thermal balance. The relation between these models and $J(P, B)$ remains open.

### Verification and files

The verifier now has 186 checks: 177 positive checks and 9 negative controls. Two new negative controls reject the superseded asymptotic order and the superseded limiting estimate; a third illustrates that the model inequalities alone do not constrain a candidate flux coefficient. Timing output was removed, and math.isqrt was replaced by an exact integer square root. Updated: proof.md, RESULTS.md, log.md, verify_certificate.py, and check_output.txt. Earlier log entries remain as history.
