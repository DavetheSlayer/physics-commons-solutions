# Revisions — PC-91182

## Revision 2 (2026-12-29)

Response to the review by @Schuture on [issue #12163](https://github.com/OpenRSI-Foundation/physics-commons/issues/12163#issuecomment-8176743950).

### Point 1 — fixed: credit Theorem 1 part 1 as a known result

- `proof.md` Section 2, `RESULTS.md`, `issue_draft.md` and the issue claim now state that Theorem 1 part 1 is a known result: Backus and Rieutord, arXiv:1606.02114v2, Sec. IV, Eqs. (35)--(41), and, for the sphere, Ivers, Jackson and Winch, J. Fluid Mech. 766 (2015), doi:10.1017/jfm.2015.27, Theorems 6.3 and 6.4.
- Lemma 1.1 now also credits these works for preserving polynomial degree under the projection. The third inequality of Theorem 1 part 2, $\ell_3 \le \ell_1 + \ell_2 - 2$, is additionally credited to Ivers, Jackson and Winch, Sec. 7, Eq. (7.3): with velocity degrees $\ell_k - 1$, their condition that the sum of the first two velocity degrees is at most the third is exactly $\ell_3 \ge \ell_1 + \ell_2 - 1$, and the spaces are closed under complex conjugation.
- What the package derives from the known decomposition is the full set of coupling degree inequalities, the other two by integration by parts, and their form in meridional indices.
- The description of the package as six new theorems has been removed.

### Point 2 — fixed: remove the claim that a case had been missed

- The previous statements that the case of even $n$ with $v_2(m) < v_2(n)$ was missed or not identified were incorrect and are removed from `proof.md`, `RESULTS.md`, `issue_draft.md` and the issue body.
- In Eq. (6) of [Zhang and Cui's note](https://github.com/DelicateNorman/inertial-wave-triads/blob/edae42e97b676734a0289e169ffebf11de9b9e5d/proof.md), let $g = \min(v_2(m), v_2(n))$, $m' = m/2^g$ and $n' = n/2^g$. If $n$ is even and $v_2(m) < v_2(n)$, then $m'$ is odd and $n'$ is even, so $(m' + n')x + m' \equiv x + 1 \pmod 2$. Hence the whole reduction is $(x+1)^n$.
- Theorem 6 now credits Zhang--Cui Eq. (6). What this package adds is the distinction between poles and zeros, the exact valuations of the exceptional roots, and the resulting weighted bound.

### Verifier

- 114 exact checks: the previous 95 and 19 new Revision 2 checks. In addition, 16 Revision 2 negative controls are rejected.
- The exact integer helpers previously imported from `math` are now implemented in the script; it imports only `sys` and `fractions`.
- Previous entries of `log.md` are retained as history and are superseded where they conflict with this revision.
- No mathematical statement or theorem conclusion was changed.
