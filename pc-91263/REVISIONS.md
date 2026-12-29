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
