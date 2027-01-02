# log.md: RMPR trajectory for PC-91266

Runtime: rmpr4-alpha `4.0.0-alpha.5`, manifest `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`. Project `/workspace/yang-mills/rmpr4/pc91266_work`, initialized through the dispatcher `scripts/activate.py --project ... init`. Source policy: literature_enabled (standing owner defaults).

1. **Contract.** Read Issue #11327 and its two intake comments; the problem is accepted as PC-91266. The target is the existence and value of $\lim M^2(L(M)-C_0)$. The fallback is the strongest unconditional improvement.
2. **Sources.** Opened the proposers' proof.md (commit 0bb7f2f): reduction in Sections 3 to 7, interpolation identity in Section 8, $J_0$ bounds in Section 9, pairing in Sections 10 and 11. Opened the abstract page of arXiv:2603.25361v1 (Rupflin and Woodward) and DLMF Sections 10.14 and 10.17.
3. **Diagnosis.** The proposers' constant $2a^2/(9\pi^3)$ has two avoidable losses. The first is the crude increment bound $|\Delta J_0|\le\sqrt{3/k}$; asymptotically the sharp value is $\sqrt{2/\pi}\,g_*/\sqrt k$ with $g_*^2=8u_*/(1+4u_*^2)$. The second is that pairs of nodes are suboptimal.
4. **Route.** We generalized to alternating blocks of length $N$ and computed the figure of merit $\Psi(\beta)=(\sum\beta)^3/(N S(\beta)^2)$. Float exploration (`explore.py`, not part of the package) gave $\Psi_2=2.7601$, $\Psi_4=3.0760$, $\Psi_8=3.1263$, $\Psi_{16}=3.1378$, $\Psi_{32}=3.1407$, $\Psi_{64}=3.1414$, apparently tending to $\pi$. We then proved $\Psi_N\ge\pi-N^{-1/2}$ for $N\ge20$ by a three-regime argument, and the barrier $\Psi(\beta)\le\pi$ by evaluating at $s=\pi$. The resulting limit constant is $a^2/(12\pi)=C_0/6$.
5. **Rigor of the block bound.** We first considered modulus-phase bounds; we switched to the DLMF 10.17(iii) remainder rule (with $\ell=1$), which gives (0.1). The small-$s$ regime is handled with $|J_1|\le2^{-1/2}$ (DLMF 10.14.1) and the cutoff $\sigma=N^{-2}K^{-1/2}$, chosen so that both regimes close. We also checked Lemma 3 numerically at $K=2000$, $N=8$: observed $0.0752$, bound $0.0807$.
6. **Certificate design.** Fixed-point Taylor enclosures for $\sin$, with an integer error recursion. The supremum of $r_N^2$ is certified by adaptive bisection with outward-rounded dyadic endpoints, plus a Dirichlet bound near $s=\pi$ and $|\sin y|\le|y|$ near $0$. Internal soundness guards (range reduction, dyadic inputs) are separate from the counted theorem checks.
7. **Fixes during verification.**
   - (a) The first sine routine accumulated error bounds in `Fraction`s with growing denominators, which was far too slow. We moved to integer error bounds.
   - (b) An `int/int` division leaked a float. Fixed with exact `Q(num, 2**P)`, and a token audit now confirms zero float use.
   - (c) The cosine lower bound $x-x^3/6$ was too weak for the $N=2$ target margin; we use the seventh-order alternating bound.
   - (d) A negative control for odd $N$ wrongly used the even-$N$ formula; it now uses $|\cos(Ns/2)|/\cos(s/2)$.
   - (e) We corrected the decimal for $g_*^2$ ($1.44922$), dropped $N=64$ to keep the CPU time small, and stopped counting internal guards as checks.
8. **Hostile pass.**
   - Checked the sign bookkeeping in Lemma 2, the correction bound $c(t)\le32/t^2$ (it needs $b\le2$; $b>2$ is handled separately), and the requirement that $N$ be even.
   - Checked the Riemann-sum uniformity on $[\epsilon,T]$ and the order of limits: $M\to\infty$ first at fixed $N$, then $N\to\infty$.
   - Checked the mean-value step for arcosh.
   - The status is stated as conditional on Input R, exactly like the proposers' lower bound.
   - The barrier is stated only for the disjoint-block linear sampling class, and the sharpness remark justifies calling it a property of the method.
9. **Verification.** 126 exact checks (10 negative controls) pass, using about 11 s of CPU. On a heavily loaded box (load average about 66 on 8 cores) the wall time was 1 to 7 minutes. Two runs gave byte-identical output; the checker exits 2 under `-O`; there are no float tokens; the only imports are `fractions` and `sys`.
10. **Freeze.** Partial progress (Theorems 1 to 5). Whether the limit exists, and its value, remain open.

## 2026-12-29 Revision 2

11. **Review response.** Addressed the single point in the maintainer's review of Issue #12395. Withdrew the closing claim of the Section 5 remark: the third-component samples at $k\pi$ do allow a constant above $C_0/6$. Restricted Theorem 5 to disjoint blocks of length fixed as $M$ grows, each bounded separately.
12. **Whole-tail bound.** Followed the maintainer's suggestion and proved Theorem 6: under Input R, the lower constant is $C_0/3=a^2/(6\pi)$, with $\tau=4/\pi^2$. Added Lemmas 6 and 7 in Section 5.1. The gain comes from retaining the fixed phase of the Hankel approximation across the tail. The earlier conclusions about the barrier's scope in entries 4, 8 and 10 are historical and are superseded by this entry.
13. **Verification.** Added Part H and five negative controls to the exact checker, using the existing DLMF inputs. Result: 295 exact checks, including 15 negative controls. No new external source was introduced.

## 2026-01-02 Revision 3

14. **Lemma 7(a).** The estimate $|J_0(ks)-1|\le(T+1)M^2\sigma$, times $\sum w_k=O(M^{-2})$, times $M^3$, is $O(M^{7/4})$ and does not tend to $0$. Re-read DLMF 10.14.1: it gives both $|J_0|\le 1$ and $|J_1|\le 2^{-1/2}$. Pairing consecutive terms gives $|w_k J_0(ks)-w_{k+1}J_0((k+1)s)|\le(w_k-w_{k+1})+w_{k+1}s$, and then $|P_M(s)|\le\pi^2/(16M)+\tfrac12 M^{-1/4}$. The inequalities used are the decrease of $w_k$, the telescope over a subset of positive steps, $k^{-2}\le(k-1)^{-1}-k^{-1}$, $K\ge\tau M^2$, and $s\le M^{-5/4}$.
15. **Constant.** Case (c) still supplies the limsup bound of Lemma 7. Theorem 6 keeps $C_0/3$. Checked $M^3\sigma=128$ at $M=16$, against a paired upper bound below $1/2$.
16. **Verification.** 345 exact checks, including 17 negative controls. Two runs gave byte-identical stdout, and `python3 -I -B -O` exits 2.
