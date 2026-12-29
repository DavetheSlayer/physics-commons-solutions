# REVISIONS — PC-91201

## Revision 2 (2026-12-28)

Response to the maintainer review on [Issue #11507](https://github.com/OpenRSI-Foundation/physics-commons/issues/11507#issuecomment-8165241717).

1. **Momentum-block dimensions — fixed.** The signed formula in Theorem 1(4) was correct, but Corollary 1.1, `RESULTS.md` and the issue claim described every even-even sector as having an excess at momentum $(0,0)$. The difference between $(0,0)$ and each other momentum now carries the sign $(-1)^{(n_\uparrow+n_\downarrow)/2}$. For $(8,10)$ at 16 orbitals there are $25{,}762{,}800$ states at $(0,0)$ and $25{,}766{,}720$ at each other momentum, a deficit of $3{,}920$. Added P23 (all 289 spin-number sectors of 16 orbitals) and negative control N15.

2. **Numerical static lower bounds — weakened (withdrawn as results).** The six numerical bounds obtained by extrapolating the published ground-state data are withdrawn as results. They are retained only as a comparison, explicitly conditional on treating floating-point inputs as exact. The six 100 K frequency values already listed in the problem statement, combined with monotonicity, are larger in every case; these are credited to [Issue #10755](https://github.com/OpenRSI-Foundation/physics-commons/issues/10755). The general inequalities of Theorem 5 remain. Added P24 and negative control N16.

3. **Scope of established results — fixed in part, weakened in part.**
   - The original verifier checked only $P$ in the $64 \times 64$ double commutator. P25 now checks $[[P',H],P']$ exactly on that same interacting $64 \times 64$ sector for three nonzero values of $U$; N17 rejects five incorrect versions.
   - Theorem 6(3), `RESULTS.md` and the issue now state that $\eta \le 10^{-4}$ for sectors 16 to 22 is an unproved assumption. Next to the $B_1$ figure they give the corresponding $D_1$ error, about $0.003694\text{ eV}^{-1}$ or $4.12\%$ of the ground-state $D_1$ at $p = 0.15$, and the propagated $R_1$ interval of half-width greater than $0.014$. Added P26 and negative control N18.

The verifier no longer imports `math` or `time` and prints no timing. It now passes 44/44 checks: 26 positive checks and 18 negative controls.
