# Revisions -- PC-91172

## Revision 2 (2026-12-28)

Response to the review by @Schuture on OpenRSI-Foundation/physics-commons#12168 ([review comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/12168#issuecomment-8176748036)).

### 1. Attribution of Theorem 1 -- fixed

- **Review:** Present Theorem 1 as known, citing Aly's generalized virial equation and the weighted energy formula, Eqs. (23) and (25) of Zhang, Flyer and Low (2006, [arXiv:astro-ph/0603011v1](https://arxiv.org/abs/astro-ph/0603011v1)), and remove novelty claims.
- **Check:** With $f=r^{\alpha-1}$, their Eq. (23) gives (2.9). The choices $f=1$, $1/r$ and $r$ give $\alpha=1$, $0$ and $2$. Their Eq. (25) is the weighted energy identity.
- **Change:** `proof.md` Section 2 now introduces Theorem 1 as a known result and maps each identity to the earlier equations. Novelty wording was removed from the summaries and the issue text. The package only rewrites these identities for a general inner radius $R$ and records the limiting arguments used here.

### 2. Comparison with the earlier helicity bound and interpretation of (2.5) -- fixed

- **Review:** Compare Theorem 2 with Eq. (35) of the same paper, and describe (2.5) as a limit on the energy of detached tori rather than a proof of their non-existence.
- **Check:** With $n=2m-1$, $\gamma=mc^2$ and $E_0=E_+(1)/2$, their Eq. (35) gives $h \le (m+1)E_+(1)/\pi - 2c\,c_0/\pi < (m+1)S/\pi$. This earlier route also yields a bound independent of $c$. Theorem 2 improves the bound written in terms of $S$ alone by the factor $\sqrt{2(m+1)}$ and covers general admissible bipolar surface profiles.
- **Change:** Added the comparison subsection to `proof.md` Section 3. Rewrote the interpretation of (2.5) throughout. The inequality (2.5) itself is unchanged.

### 3. Existence step in Theorem 3(3) -- weakened

- **Review:** Prove the existence step, including the map, weighted spaces, degeneracy at the poles and invertibility of the linearization with unknown $c$, or label that part as not fully proved.
- **Check:** The previous argument checked only homogeneous linearized modes and then invoked the Implicit Function Theorem. This does not supply the missing analysis.
- **Change:** Moved the statement out of Theorem 3 and labelled it heuristic statement 3.3, not fully proved. Wrote down a candidate map after substituting $U=(1-x^2)v$ and listed the missing steps. The proposed title describes the non-optimality claim as conditional. Theorems 3(1), 3(2) and 4 do not depend on this step.

### Verification

`verify_certificate.py`: 679/679 positive checks (605 previous and 74 added) and 22/22 negative controls (8 previous and 14 added). The added checks include textual consistency checks on the attribution and scope of the revised documents.
