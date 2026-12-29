# PC-91199 Revisions

## Revision 2 (2026-12-28)

Answer to the maintainer review of 2026-12-28 on OpenRSI-Foundation/physics-commons#11442.

### Point 1: Theorem 5 (if-and-only-if without proof)

**Verdict: weakened (Theorem 5 withdrawn as a theorem, kept as Remark 5 with necessary conditions only).**

The maintainer is right on every count. The statement claimed "a finite network attains $R_*$ if and only if there exists a finite tight-rod network satisfying 1-4", but:
- only the "only if" direction follows from Theorems 1-4, and no argument was given for the converse;
- the symbol $\mathcal{N}$ denoted both the given network and the network asserted to exist;
- it did not say for which dual potential the rods are tight;
- none of the 36 checks tested it, so the old description "verified by the 36 checks" was wrong for this item.

Change (proof.md, Section 7): Theorem 5 is withdrawn. Remark 5 fixes $s = R_*$ and the set $\mathcal{Z}$ of all admissible duals at $s = R_*$ (non-empty by Zhang-Cui [1, Sections 6-7]) and, for a single given network $\mathcal{N}$ attaining $R_*$, lists necessary conditions: (0) the known tight-rod criterion of Zhang and Cui [1, Section 6]: every rod is tight for every $Z \in \mathcal{Z}$, with a strictly interior $Z^\circ$ from [1, Section 8]; (1) a free vertex in $W_{13} \cup W_{32} \cup T_{31}$ (Corollary 1); (2) Theorem 2 for $Z^\circ$; (3) Theorem 3B for every $Z \in \mathcal{Z}$ and Theorem 3A for the network's own harmonic adjoint (stated explicitly as not an element of $\mathcal{Z}$); (4) Theorem 4 / Corollary 2 for every $Z \in \mathcal{Z}$. No sufficiency is claimed. The verifier now says explicitly that no check tests the converse, and NEG-16 shows that conditions 1-2 alone hold for two six-rod networks whose ratios are below the known lower bound $4.5057 < R_*$.

### Point 2: the 6-rod witness and the earlier bridge

**Verdict: fixed (credit added; witness removed from the results and kept only as an illustration of Theorem 1).**

We opened *When a bridge beats every stack* (DelicateNorman/thermal-bridge at commit e1b7d4fe5f91776499b8e0c31163b756741df710, proof.md Section 5). Its six-rod bridge has the same connections and materials as ours ($HP$: $C$, $PD$: $B$, $PQ$: $C$, $HJ$: $C$, $JQ$: $A$, $QD$: $A$), with $P = (21/17, 2)$, $J = (749/284, 1)$, $Q = (8/11, 23/11)$. Re-derived in exact arithmetic (POS-23): all six balances vanish, the totals are $12019756/1762475$ and $2676103/1762475$, and the ratio is $12019756/2676103 \approx 4.4915147$, larger than our $2150912/479025 \approx 4.4901874$ by exactly $1701561964/1281920239575$.

Not raised by the maintainer: our witness is the instance $M = N = 1$ ($a_0 = 18/25$, $b_0 = 1/10$, $x_0 = 47/200$, $y_0 = 0$) of the branch construction of Zhang-Cui [1, Sections 12-14]; POS-14 now checks that the closed totals of [1, Section 14] reproduce our exact ratio. This is credited too.

Change: the claim (issue body), RESULTS.md and proof.md Section 6 now state that [3, Section 5] already gives a six-rod bridge with the same connections and materials and a larger ratio; our example is presented only as an illustration of Theorem 1 (both bridges have $Q \in W_{13}$). The small-size statement now reads $R_6 \ge 12019756/2676103$ [3].

### Other changes

- "Five unconditional structural and reduction theorems" is replaced by "four structural theorems"; Theorem 4 is labelled as conditional on differentiability of the dual at the vertex.
- Verifier: the time import and runtime output are removed; added POS-23, POS-24, NEG-15, NEG-16, NEG-17; POS-14 asserts the exact ratio. Result 24/24 positive checks and 17/17 negative controls (41/41).
- Theorems 1-4 are unchanged; they were not re-audited in this revision.
