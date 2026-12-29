# REVISIONS -- PC-91229

## Revision 2 (2026-12-29)

Response to the maintainer review on [issue #12342](https://github.com/OpenRSI-Foundation/physics-commons/issues/12342#issuecomment-8178854654).

1. **Framing and earlier work: weakened.** Credited [Nataliya Polikarpova, #12096](https://github.com/OpenRSI-Foundation/physics-commons/issues/12096), the earlier accepted submission proving $M - 1 \le \ell_{\max}^{\mathrm{crit}}(M) \le 17M$ at order $M$, and [Qingyun Qian, #12075](https://github.com/OpenRSI-Foundation/physics-commons/issues/12075), the earlier submission reporting $36M$. Removed the statements that the general linear-versus-superlinear question remains open and that the Theorem 4 bound is sharp. Theorem 4 is presented as smaller than $17M$ at $M = 4, 5, 6$ (31, 57, 92 versus 68, 85, 102) and weaker for every $M \ge 7$; Theorem 1 settles $M = 3$. The introduction, RESULTS.md and issue body now lead with results not contained in #12096. Theorem 2(2) notes that #12096 uses the same collision factor. The proposed title drops "Sharp" and changes "exact M=3,4 classification" to "exact M=3 classification", because $\ell_{\max}^{\mathrm{crit}}(4)$ is not determined.
2. **Common rotation in Theorem 3(2): fixed.** Added Lemma 3.1. Along the divisor chain, $d_j b_j \equiv \sum_{i<j} z_{j,i} b_i \pmod a$ with centred $|z_{j,i}| \le \lfloor d_i/2 \rfloor$. The corresponding invariant has degree at most $S_j M/a \le M$, where $S_j = d_j + \sum_{i<j}|z_{j,i}| \le a$. Induction along the chain then gives a unique common $k \in \mathbb{Z}/a\mathbb{Z}$. The statement of Theorem 3 is unchanged.

Verification: 15,772 theorem checks + 36 adversarial negative controls = 15,808 exact checks (formerly 15,340 + 30 = 15,370).
