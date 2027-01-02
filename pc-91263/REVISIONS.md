# Revisions — PC-91263

## Revision 2 (2026-12-29)

Response to the review by @Schuture on [issue #12376](https://github.com/OpenRSI-Foundation/physics-commons/issues/12376#issuecomment-8179677762).

### Point 1 — fixed: attribution of the spectral results

- Theorem 1 is now presented as Chenciner's result, *Are there perverse choreographies?*, Propositions 1-2. The coordinatewise form for general Euclidean dimension is a restatement.
- Theorem 3(a) is now presented as an immediate corollary of Chenciner's Proposition 2 and the collision argument on the subspace carrying the motion (see also his Remark 2). If every frequency not divisible by the prime $p\mid n$ lies in $S$, the curve has period $T/p$, so bodies $i$ and $i+n/p$ collide. This collision proof replaces the previous extreme-body proof.
- The impossibility of a full-spectrum mass deviation is likewise credited as known.
- Theorem 3(b) is described only as measuring the reach of the single-extreme-body sign argument, which returns the same condition.

### Point 2 — weakened: small-$n$ lists and claimed contribution

- The previous lists for $n=4,5,6$ are withdrawn as results and are marked as superseded in proof.md. They were removed from RESULTS.md and the issue body. The verifier still prints the old census, labelled as historical.
- Chenciner, Propositions 3-4, excludes planar perverse choreographies for $n\le5$ and leaves only $S=\{3\}$ for six bodies in the plane. Tibboel, arXiv:2003.10694v4, Theorem 1.2, covers the higher-dimensional cases stated there.
- The claimed contribution is now limited to the Fourier gaps for $p\wedge\dot p$, $h$, $w$, $C_k$ and $R_k$.

### Verifier

- 23,815 exact checks: the previous 23,692 and 123 new checks in [G]. In addition, 17 negative controls: the previous 10 and 7 new ones.
- Previous entries of log.md are retained as history.

## Revision 3 (2026-01-02)

Response to the review by @Schuture on [issue #12376](https://github.com/OpenRSI-Foundation/physics-commons/issues/12376#issuecomment-8191574902).

### Point 1 — weakened: the quadratic relation is Celli's

- Opened M. Celli, *Sur les distances mutuelles d'une chorégraphie à masses distinctes*, C. R. Acad. Sci. Paris, Ser. I 337 (2003) 715-720, from the Numdam pdf at the doi https://doi.org/10.1016/j.crma.2003.10.014. The pages used are the abridged English version on p. 716, Lemma 1.2 and Lemma 2.1.
- The abridged English version states the absolute equilibrium for $\mu_i=m_i-m$ and the relation $\sum_{i<j}\mu_i\mu_j/\|q_j-q_i\|^\alpha=0$. Lemma 1.2 is the equilibrium. Lemma 2.1 writes the sum as $-\lambda\cdot F$ for a zero-multiplier central configuration of mass-sum zero; the abridged version applies this to the equilibrium, where the right-hand side vanishes. For the Newtonian exponent $\alpha=1$ this is $\sum_{i<j}\mu_i\mu_j/r_{ij}=0$, not only the distance-ratio bound of Theorem 0.1. The earlier attribution, which mentioned only the ratio bound and only the abstract, is withdrawn.
- Lemma 1.3 of the same note is the different identity $\sum_{i<j}\mu_i\mu_j\|q_j-q_i\|^2=0$. It is not the relation credited here. A rational example has the squared-distance sum equal to $0$ and the Newtonian sum equal to $-7$.
- Theorem 2 now states what it adds: the polarised form on all of $D$, the cosine and phase identities, and the Fourier gaps of $C_k$ and $R_k$. Vanishing of the quadratic form on the line $\mathbb R\mu$ does not imply vanishing on a larger $D$. The gaps for $p\wedge\dot p$, $h$ and $w$ in Theorem 4 are unchanged, and the gap for $p$ remains Chenciner's. No title change.

### Verifier

- 23,857 exact checks (the previous 23,815 and 42 checks in [R3]) and 20/20 negative controls (the previous 17 and 3 new ones).
