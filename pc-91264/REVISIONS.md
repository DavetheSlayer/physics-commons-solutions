# REVISIONS: PC-91264

## Revision 2, 2026-12-29

Response to the review by @Schuture on OpenRSI-Foundation/physics-commons#12363.

### 1. Attribution to Zhang and Cui: fixed

Opened [Issue #11308](https://github.com/OpenRSI-Foundation/physics-commons/issues/11308) and Zhang and Cui's [proof.md at commit 3453a170](https://github.com/DelicateNorman/evaporating-square-array/blob/3453a170fff1059dce13318b0ad7ec034bf768f0/proof.md). Their Section 4 gives the reflection ordering and the center dying last; Section 5 gives the exact sum for $E_N$ from the central potential; Section 6 gives the outward dipole moments; Section 10 gives boundedness of $E_N$. Their Section 2 states the stronger result $E_N\to C(a)<0$ (Sections 22 and 26). Theorem 1 also overlaps their Sections 3 and 6.

The issue's builds-on field and claim, proof.md and RESULTS.md now credit these results. proof.md has a table separating repeated results from what is added here: the explicit remainder bound and the explicit constants for finite $N$ in Corollary 4 and Theorem 5. The explicit bounds in their Sections 27–29 concern the limiting constant. Also disclosed: the lower bound of Corollary 4 tends to $-\infty$ as $N\to\infty$, so its earlier description as $N$-uniform two-sided control was too strong. The earlier description of the submission as an independent solution is withdrawn.

### 2. Theorem 5: weakened

Theorem 5 is now stated only as a bound on $\sum_{k\in I_N\setminus I_M}D_k^{(N)}$, the center terms of the drops outside $I_M$, computed in the larger array. The difference is
$$E_N-E_M=\sum_{k\in I_M\setminus\{0\}}\Big(D_k^{(N)}-D_k^{(M)}\Big)+\sum_{k\in I_N\setminus I_M}D_k^{(N)}.$$
Outer drops change the inner terms; proof.md shows that the inner fluxes already differ at $t=0$. The earlier inferences about how much distant drops can raise $E_N$, and about the channel through which slower effects enter, are withdrawn from the claim, proof.md and RESULTS.md. No decaying bound on $E_N-E_M$ is proved here.

### Verifier changes

Added Block D and eleven negative controls. Replaced `math.isqrt` by an exact integer Newton square root; the certified constants are unchanged. The verifier now passes 5325 positive checks and rejects 19/19 negative controls (5344 total).
