# Revisions — PC-91241

## Revision 2 — 2026-12-28

Response to the maintainer's review on issue #12034.

### Point 1 — Theorem 3(1) and the scope of the two-scale comparison

**Verdict: fixed and weakened.**

The maintainer is correct. For the bridge $(L,\epsilon,L)$ with relative angles $\pi/4$, fixing $L$, $y$ and $Y>y$ makes $\epsilon Y\to0$ as $\epsilon\to0$. The two conditions in the previous statement were incompatible, and the deficit ratio tends to $Y/y$.

- **Fixed scales and fixed ratios.** Theorem 3(1a)–(1b) in [proof.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/{{SHA}}/pc-91241/proof.md#4-theorem-3-exact-3-plate-two-scale-obstruction-families) now states the correct fixed-scale limit and proves that this bridge satisfies $\Delta(iMy)\ge c_M\Delta(iy)$ for every fixed $M>1$, where $c_M=(1-e^{-2})/(48\log(4M))>0$.
- **Growing ratio.** Theorem 3(1c) restates the failure under the joint conditions $Ly\to\infty$, $\epsilon y\,e^{2Ly}\to0$ and $\epsilon Y\to\infty$. These imply that $Y/y$ grows faster than $e^{2Ly}$.
- **Separate fixed-ratio family.** Added Theorem 3(3), reusing the cancellation construction of Theorem 3(2) with $e^{t_{2,n}y}=1+2^{-n}$. For fixed $y$, the middle plate tends to zero thickness, both angles satisfy $|\cos\phi_j|>3/5$, and the deficit ratio at $Y=2y$ tends to zero as $L_n$ grows.
- **Scope.** Withdrew "sharp classification", the wording that dropping either restriction makes the comparison fail "unconditionally", and the statement that neither restriction can be removed. Updated proof.md, RESULTS.md and the issue body. Added a remark showing that the cancellation construction with fixed $e^{t_2y}=4/3$ also fails at $Y=2y$, although every plate then has a fixed positive minimum thickness and $|\cos\phi_j|=3/5$. That middle plate does not meet the stronger condition $e^{-2t_jy}\le\mu^2/128$ of Theorem 4. These examples say nothing about whether the inverse-square loss itself fails.

### Verification changes

Removed the time import and timing output from verify_certificate.py. Added 14 exact checks for the corrected statements and four negative controls (NC-7 through NC-10) rejecting superseded statements. Regenerated check_output.txt: 5/5 theorem groups, 14/14 Revision 2 checks and 10/10 negative controls pass.

Theorems 1, 2, 4 and 5 are mathematically unchanged.
