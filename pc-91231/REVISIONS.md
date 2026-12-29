# REVISIONS — PC-91231

## Revision 2 — 2026-12-29

Response to @Schuture's [review of #12179](https://github.com/OpenRSI-Foundation/physics-commons/issues/12179#issuecomment-8176971555).

### 1. One-preparation-call bound — weakened
- The maintainer is correct. The equality comb for $a_2=2/3$ satisfies $\mathrm{Tr}_{I_2}C^{(2)}=I/3$ on $P,O_1,I_1$.
- [proof.md](proof.md), Theorem 1(3) and its proof, now gives an explicit realization: Call 1 acts on half of a maximally entangled pair independently of the data, and a fixed isometry prepares Call 2. The prefix can be extended to an exact transposition circuit by undoing the two calls with forward implementations of $U^\dagger$ ([2, Corollary 2] in proof.md) and then applying an exact transposition circuit.
- Withdrew $a_2\ge 7/8$ and the derived budget $a_3+a_4+a_5+a_6\le 1/8$ for this branch. The branch now has the sharp general bound $a_2\ge 2/3$.
- Explained that $Q_k^{(1)}=\alpha_k I_3$ describes the data going directly into Call 1.
- Updated RESULTS.md and the verifier. The earlier check supporting $7/8$ was replaced by checks of the counterexample and negative controls rejecting the withdrawn claims.

### 2. Parallel formula — fixed
- Theorem 3 in proof.md, RESULTS.md, and the issue body now present $F^*_{\mathrm{par}}(n,3)=\lambda_{\max}(M_n^\top M_n)/9$ and $(4+\sqrt{3})/9$ as consequences of known results: Quintino and Ebler, arXiv:2109.08202v3, Theorem 3; Yoshida et al., arXiv:2408.11902v3, Theorem 1 and Eq. (10); Mozrzymas et al., arXiv:1707.08456v1, Definitions 3 and 10 and Theorems 23 and 30.
- arXiv:2109.08202 is by Quintino and **Ebler**; the package cites the authors listed on that paper.
- Added a proof that removing a box, as in this package, and adding a box, as in Yoshida et al., give the same Gram matrix for every $n$. The package's contribution in this section is limited to the exact evaluation and its arithmetic certificate.

### 3. Earlier submission #11824 — fixed
- Cited Huai-Ming Yu's accepted submission [#11824](https://github.com/OpenRSI-Foundation/physics-commons/issues/11824) in proof.md, RESULTS.md, and the issue body.
- Removed all statements that unrestricted exact six-call feasibility remains open.
- Stated what this package adds relative to #11824: the sharp differential bound $a_2\ge 2/3$ with its preparation-call realization, exact certificates for sequential $n=1,2,3$, and the exact evaluation of the known parallel formula at $n=6$.

### Other changes
- Labelled the numerical three-slot prefix observation as uncertified.
- Proposed a title correction because the former title referred to multiple sharp second-call bounds and described exact sequential optima for all $n\le 3$, whereas $n=3$ has only an upper bound.
- Verifier: 115/115 exact checks, including 8 negative controls.
