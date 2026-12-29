# Revisions — PC-91270

## Revision 2 (2026-12-29)

Response to the review by @Schuture on [issue #12351](https://github.com/OpenRSI-Foundation/physics-commons/issues/12351#issuecomment-8178859589).

### Point 1 — weakened: Theorem 3(c) restricted

- The issue claim, the open-part summary and RESULTS.md stated the bound $\dim(V \cap \mathcal{S}) \le 42 - 3q$ for $q \ge 3$ general entangled $\mathcal{S}/\mathcal{T}$-decoupled bases. The proof gives only $42 - \sum_j d(B_j)$, and uses $d(B_j) \ge 3$ only for entangled LU-stabilizer bases.
- The review's basis $\{|00\rangle, |11\rangle, (|01\rangle+|10\rangle)/\sqrt{2}, (|01\rangle-|10\rangle)/\sqrt{2}\} \otimes \{|0\rangle, |1\rangle\}$ is decoupled and has $d(B) = 2$. Six explicitly listed rotated and relabelled copies have $\dim(V \cap \mathcal{S}) = 27 > 24 = 42 - 18$. We credit the reviewer for this counterexample.
- The $q \ge 3$ bound $42 - 3q$ is now stated only for entangled LU-stabilizer bases, or more generally decoupled bases with $d(B) \ge 3$. For general entangled $\mathcal{S}/\mathcal{T}$-decoupled bases, $\dim(V \cap \mathcal{S}) \le 42 - 2q$, which rules out sufficiency for $q \ge 4$. The case of three general decoupled bases with $d(B) = 2$ is not excluded by this bound.
- Updated proof.md, RESULTS.md and the issue body.

### Point 2 — fixed: Theorem 4 equation count

- The phrase "common codimension-21 quadratic variety" is withdrawn. $\mathbb{CP}^7$ has real dimension 14, so a nonempty subset cannot have codimension 21.
- Theorem 4(1) now says that all 48 vectors lie in the common real set $\mathcal{X}_W \subset \mathbb{CP}^7$ cut out by $27 - \dim(W) \ge 21$ real quadratic equations, which need not be independent. No codimension is claimed. The other parts of Theorem 4 are unchanged.
- Added an illustrative example of 21 quadratic equations whose differentials at $|000\rangle$ have rank 13.
- Updated proof.md, RESULTS.md and the issue body.

### Verifier

- 1,874 exact theorem checks: the previous 1,832 and 42 new checks in Section 7. In addition, 19 negative controls: the previous 15 and 4 new ones.
- Previous entries of log.md are retained as history.
