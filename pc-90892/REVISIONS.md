# PC-90892: Revision record

## Revision 2 (2026-12-28)

This revision answers the maintainer review by @Schuture on OpenRSI-Foundation/physics-commons#8536 (2026-12-26). [1] denotes Giannisis Manes, Subramanian, and Jiang, arXiv:2610.00561.

### Point 1: linear independence of the reduced constraint matrices (Theorem 2)

**Verdict: weakened (restated as a formal count), with a new exact certificate for $2 \le d \le 8$.**

- We do not have a proof that the reduced constraint matrices are linearly independent for all $d$. Theorem 2 now states $K_d^\pm$ as **formal counts**: one reduced matrix per copy of a nontrivial irrep of $\operatorname{End}(C_d)$ in $\mathcal{W}_d$. These counts bound $\dim \mathcal{B}_d^\pm$ from above.
- The dependent wording is adjusted:
  - Theorem 2(2), odd $d$: "exact square real projective complete intersection" becomes "the $m_r - 1$ real quadrics (a square system by formal count; no complete-intersection claim)".
  - Theorem 2(3): "strictly overdetermined" becomes "more formal real equations than dimension; this alone does not exclude real solutions".
  - Theorem 5: "strictly overdetermined by $+1$" becomes "one more formal equation than degrees of freedom".
  - Theorem 6: "strictly overdetermined" becomes "formally overdetermined".
  - Theorem 7: "basis of $2m_r - 2$ matrices" becomes "the $K_d$ reduced matrices, which span $\mathcal{B}_d$ and form a basis whenever $\dim \mathcal{B}_d = K_d$". "Real projective complete intersection" becomes "real projective variety".
- **New Proposition 2.1 (certificate P19):** For $2 \le d \le 8$, $\dim_{\mathbb{R}} \mathcal{B}_d = 2m_r - 2$ exactly. The ranks are $0, 2, 2, 6, 4, 12, 8$, so the reduced matrices are linearly independent there and the counts $K_d^\pm$ are exact dimensions.
  - The computation is exact (Gaussian rationals). It uses explicit equivariant bases of $M_{C_d} \otimes C_d$, checked on generators, and all photon-loss pairs of order $1, \dots, d-1$, with the trivial-irrep part projected out.
  - `--extended` also gives equality at $d = 9, 10$ (ranks $20, 12$).
- New negative controls:
  - N13 shows that the multiplicity count alone can overestimate the dimension (count $6$, rank $4$ at $n = 7$, loss orders $\le 4$).
  - N14 shows that the rank test is sensitive (dropping order $k = d - 1$ lowers the rank for $3 \le d \le 8$).

### Point 2: credit for known results

**Verdict: fixed.**

- **Theorem 1** is Propositions 2 and 3 of [1] (Supplementary Sec. VI.3-VI.4), and is now labelled so. We add only a self-contained character computation in place of Gross's tables.
- **Theorem 3:**
  - The $d = 2$ code is the four-photon Chuang-Leung-Yamamoto code, $(|4,0\rangle + |0,4\rangle)/\sqrt{2}$ and $|2,2\rangle$ (P22).
  - The $d = 3$ and $d = 4$ codes are the earlier codes of Gross (PRL 127, 010504 (2021)), as identified in [1]. Distance $4$ for the $n = 13$ code is shown in [1], Sec. VII.3.
  - New exact checks: our $d = 3$ pair is $2I$-invariant and carries $2'$ (P22). Our $d = 4$ codeword is exactly [1]'s $|\overline{0}_\phi\rangle$ (Eq. (S274)) with $e^{i\phi} = (-3 + 7\sqrt{7} i)/(4\sqrt{22})$, i.e. $\cos\phi = -3/(4\sqrt{22})$ (P20). The other sign choices are rejected (N15).
  - What remains ours is the polynomial presentation and the independent zero-float KL certificates.
- **Theorem 4** is now presented as a direct consequence of [1], Eq. (S279):
  - [1]'s basis vectors are real multiples of $u_0 - u_1$ and $u_0 + 13 u_1$, so $\theta_M$-real codewords have $e^{i\phi} = \pm 1$, where $\frac{975}{98}(3 \pm 4\sqrt{22}) \ne 0$.
  - The verifier re-derives [1]'s matrix elements $330/7$, $104/7$, $20\sqrt{4290}/7$ and Eq. (S279) exactly (P21).
  - The resultant computation is kept as an independent re-derivation. "Unconditional" is removed.

### Point 3: exact algebraic existence for $d \ge 5$

**Verdict: fixed.** The statement that exact algebraic existence for $d \ge 5$ remains open is removed from proof.md, RESULTS.md and the issue body. The corrected text says:
- [1], Sec. VII.3, reports a symbolically verified exact $(n, d) = (28, 6)$ $2O$ construction.
- [1] constructs $d = 5$ and $7 \le d \le 10$ numerically (Table S1).
- Exact algebraic existence at $d = 5$ and $d \ge 7$ is not established by this package.

### Other changes found during the audit

- Theorem 7(1) previously said "Conjecture 4 holds at distance $d$ iff ...". Conjecture 4 does not fix the irrep $C_d$, so the equivalence now concerns codes carrying $C_d$, which is sufficient (not necessary) for Conjecture 4. In Theorem 7(2), "strictly sufficient" becomes "sufficient". Theorem 7 is renamed "Reformulation" and credited to Theorem 1 of [1].
- The headline "six unconditional theorems" and "Exact Conditional Reduction Theorem" are softened throughout.
- `verify_certificate.py` no longer imports `math` or `time` and prints no timing (the old summary printed a floating-point elapsed time). The new checks are P19-P22 and N13-N15. The totals are now 22/22 positive and 15/15 negative.

### Files changed

`proof.md`, `RESULTS.md`, `log.md`, `verify_certificate.py`, `check_output.txt`; added `REVISIONS.md`.
