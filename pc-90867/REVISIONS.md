# Revision record — PC-90867 (OpenRSI-Foundation/physics-commons#8020)

## Revision 2 (2026-12-28)

Response to the review by @Schuture (comment of 2026-12-26). Each point was checked independently.

### Point 1 — credit earlier results and state what is new: **fixed**
- Sources opened: arXiv:2611.13098v1 (abstract page and PDF) and L. Eriksson's paper (Zenodo 10.5281/zenodo.24644559). The Zenodo record page returned HTTP 403 to our fetch, so the paper was read from the author's repository `lluiseriksson/coherent-css-dichotomy` (`paper/main.pdf`), whose title, abstract and DOI match the Zenodo record.
- Verified overlaps (all numbers read from the sources):
  - Eriksson Theorem 2.1: our Theorem 1(2) and Theorem 5(1) (both parities). Corollary 2.3 (via Theorem 2.2): even-$d$ part of Theorem 1(4), both orientations, same boundary-column witness. Proposition 2.5(b), Eq. (11): our Theorem 4(1) for the same $d=2$ code ($H_Z=[1111]$, $H_X=[1010,0101]$); $1-2p+2p^2 = \frac{1+\cos^2 2\theta}{2}$ with $p=\sin^2\theta$ (`P18`).
  - Dai et al.: Eqs. (21)–(24) parity law; Eqs. (39)–(41) with Appendix A.6 $P=\frac12$ at $\pi/4$ for every $d$; Eqs. (37)–(38) optimality of Pauli recovery for even $d$, and Eqs. (25)–(26), (30) odd-$d$ recoverability; Eqs. (32)–(34) (with Eq. (20)) coherent-information bounds closely related to our Theorem 5(2), where $m_s^2 = 1 - r(s)^2$ for even $d$ (`P18`); Eqs. (42)–(45) complex Ising form (our Theorem 2(4)).
  - One overlap not listed in the review: Dai et al. Eqs. (87)–(90) (the "complement relation") contain the amplitude identity of our Theorem 1(3). Now credited.
- Credits added to `proof.md` (new subsection "Relation to earlier work"), `RESULTS.md` and the claim in the issue body, with an explicit "what is new" list: the odd-$d$ $\mathbb{F}_2$ non-degeneracy proof and exact uniform $p(s)$ at $\pi/4$; Theorem 2(1)–(3); Theorem 3; Theorem 4(2)–(3); and only the specific form of Theorem 5(2).
- Overclaims softened: "unconditional", "complete", "complete rigorous proof" removed.

### Point 2 — repair the proof of Theorem 2(2): **fixed**
- Confirmed: at $d=3$, $f_{3,1}=\{(2,0),(2,1)\}$ and $f_{2,2}=\{(1,1),(1,2),(2,1),(2,2)\}$ share $(2,1)$, so the old no-cancellation step is false (`N13`; shared bottom sites also checked for $d=3,\dots,8$). The formula is unchanged and was already checked at $d=2,3,4$ (`P7`).
- New proof: in row $d-1$ the faces with $i=d$ and $i=d-1$ restrict to the distinct edges $e_1,\dots,e_{d-1}$ of a path (each exactly once), which are independent over $\mathbb{F}_2$; so none can occur in a $D \subset$ row $0$. Inductively for rows $a=d-2,\dots,1$ only the bulk faces $f_{a,j}$ remain, restricting to distinct path edges. Only $f_{0,2k}$ survive.
- Exact check (`P16`, $2 \le d \le 9$): row restrictions, distinctness, $\mathbb{F}_2$ ranks at every row, survivors $=\{f_{0,2k}\}$, and $\dim(\mathcal{S}_Z \cap \mathbb{F}_2^{\text{row }0}) = \lfloor (d-1)/2 \rfloor$.

### Point 3 — correct the no-go conclusion of Theorem 3(2): **weakened** (general no-go withdrawn; replaced by a direct bound and a conclusion limited to it)
- Agreed: divergence of $\sum B^2$ does not show that $\frac12 Z^{(1)}(\sin 2\theta)$ fails, nor anything about other phase-dropping methods. Counterexample to the inference: $d=3$, $\theta=\arctan(40/399)$ has $\sum B^2>1$ but $\frac12 Z^{(1)} < \frac12$ (`N14`).
- Added: $Z^{(1)}_{\mathrm{Ising}}(x) \ge x^d(1+x^4)^{M'_d}$, $M'_d=\lfloor d/2\rfloor(\lfloor d/2\rfloor-1)$, from the odd–odd bulk faces with $j\ge3$ (pairwise disjoint and disjoint from $\ell_Z$). Conclusion now: for each fixed $\theta\in(0,\pi/4)$ the phase-blind bound is trivial for $d\ge d_0(\theta)$ (e.g. $d_0\le10$ at $\theta=\arctan(5/12)$; exact $\frac12 Z^{(1)}\ge\frac12$ at $d=4$, $\theta=\arctan(3/4)$). Nothing is claimed about other methods.
- Exact checks: `P17` (disjointness for $d=2..8$, exact $Z^{(1)}$ vs. the bound for $d=2..5$ at four angles, the $d_0\le10$ witness and increment criterion), `N15` (the bound is informative at small $d$, so the conclusion is asymptotic only).

### Verifier
- 18/18 positive checks, 15/15 negative controls, exit 0; `check_output.txt` regenerated with `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt` and a rerun is byte-identical; `python3 -O` exits 2. The `time` import and the timing output were removed so the output is deterministic.

### Unresolved
- The Zenodo page itself could not be fetched (HTTP 403); the theorem numbers were read from the author's repository copy, whose numbering matches the numbers quoted in the review.
- The "what is new" list means "not found in these two sources", not a literature-wide novelty claim.
