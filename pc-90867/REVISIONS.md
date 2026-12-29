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

## Revision 3 (2026-12-28)

Response to the newest review by @Schuture (comment of 2026-12-29 UTC, round 2). Only that review is answered here; the Revision 2 answers above stand. Each point was checked independently. Source opened: S. Tamiya, M. Koashi, "Proof of a positive coherent-error threshold for topological quantum codes", arXiv:2609.20708v1 (abstract page and full text); every equation and theorem number below was read from it.

### Point 1 — credit Tamiya–Koashi for the identities of Theorem 2(1): **fixed**
- Verified: their phases $f_\alpha(y)$ (Eq. (89)), convolution $g_{\alpha,\beta}$ (Eq. (92)), the product formula Eq. (93), and Lemma 5 (Eqs. (103)–(106)) with weight $i\tan(2\theta_j)$. Their $A_{s,u}$ (Eqs. (49), (84)–(85)) is our $A_{s,u}$, with $H_X \leftrightarrow F_X$ and $O_X \leftrightarrow \ell_X$.
- Their Eq. (93) is for $A_{s,u} A_{s,v}$. Conjugating one amplitude ($f_\alpha \to \overline{f_\alpha}$) moves the active qubits from the complement of $W = \operatorname{supp}(\mu\ell_X + xH_X)$ to $W$ and changes the weight to $-i\tan 2\theta$. Averaging over $\alpha$ then gives all four identities of Theorem 2(1); the sign of $i$ drops out for the cosets involved. We agree this is only a relabelling of the Fourier variable.
- Changes: Theorem 2(1) is now marked "due to Tamiya–Koashi; re-derived here" in `proof.md`, `RESULTS.md` and the claim, and it is removed from the list of new results. A short translation paragraph is added to the proof of Theorem 2. The closed form $\widehat{\Delta}(0)$ and the Parseval sandwich (Theorem 2(2)–(3)) are still listed as new; we did not find them in the paper.
- Checks: `P19` verifies their Lemma 5 exactly as published, and verifies that the conjugated form reproduces all four identities at every Fourier variable ($d = 2, 3$; $\theta = \arctan\frac{3}{4}, \arctan\frac{5}{12}$). `N16` shows that the unconjugated combination is not $\widehat{p}$.

### Point 2 — Tamiya–Koashi Theorem 1 versus Theorem 3(1): **fixed**
- Verified: Theorem 1 (Eqs. (60)–(65)) and its application to the rotated surface code (Eq. (66): $(r,c) = (4,2)$, $\Delta_0 = 6$, $k_0 = 1$, $\delta_{\mathrm{th}} = 1/(e(6e+7))$). Their $F_e^{\mathrm{ML}}$ (Eq. (59)) equals our $P(d,\theta)$. Their theorem gives $1 - P(d,\theta) \le d^2 e^{-bd}$ with $b > 0$ at every angle with $\tan 2\theta < \delta_{\mathrm{th}}$, a bound independent of $d$. This is stronger than the limit in our Theorem 3(1), which covers only angles of order $1/d$.
- Changes: `proof.md` now says this after Theorem 3(1) and in "Relation to earlier work". The limit is no longer claimed as new. Only the cylinder lemma for an arbitrary Pauli decoder and the explicit inequality at each finite $d$ are claimed. At small $d$ that inequality is informative at some angles outside their hypothesis: at $d = 3$, $\theta = \arctan(40/399)$, we have $\tan 2\theta = 31920/157601 > \delta_{\mathrm{th}}$ (with $\delta_{\mathrm{th}} < 1/62$ certified exactly), while $1 - P \le \mathrm{cyl}^2 < 1/2$. "What remains open" now records that their theorem settles the Task below $\delta_{\mathrm{th}}$.
- Also credited, although the review did not ask for it: the Remark in their Sec. VI.1, Eqs. (84)–(88), contains our phase-blind bound $1 - P \le \frac{1}{2} Z^{(1)}_{\mathrm{Ising}}(\sin 2\theta)$ (Theorem 3(2)). Their Eq. (88) also gives $Z^{(1)}_{\mathrm{Ising}}(t) \ge t^d (1+t^4)^{|F_Z|}$, which is stronger than our Revision 2 bound $x^d (1+x^4)^{M'_d}$. Theorem 3(2) is now credited to them, and only our worked examples of where the bound becomes trivial are listed as ours.
- Checks: `P20` (Theorem 1 constants for this code, the $d = 3$ example, and their Eq. (88) bound against exact $Z^{(1)}_{\mathrm{Ising}}$ for $2 \le d \le 5$ at four angles).

### Point 3 — proof of Theorem 3(3): **fixed**
- Confirmed: $Z_{E_0(s)} \Pi_s Z_{E_0(s)} = \Pi_0$, so every term of the old observable acts on the zero-syndrome space. For the trivial decoder at $\theta = \arctan\frac{3}{4}$, the old observable has norm $2^{|F_X|}$ (4 at $d = 2$, 16 at $d = 3$) and the wrong expectation value (`N17`).
- Repair, as the maintainer suggested: $O_{\hat{\mu}} = \sum_s (-1)^{\hat{\mu}(s)} \Pi_s X_L \Pi_s = X_L \sum_s (-1)^{\hat{\mu}(s)} \Pi_s$ is Hermitian with $O^2 = I$, so its norm is $1$. With $|s,\pm\rangle = Z_{E_0(s)}|\bar{\pm}\rangle$ and $\mu(E_0(s)) = 0$, we get $\operatorname{Tr}(O_{\hat{\mu}} \mathcal{E}_\theta(|\bar{+}\rangle\langle\bar{+}|)) = \sum_s (-1)^{\hat{\mu}(s)} \Delta_\theta(s)$. The rest of the proof and the bound $P \le \frac{1}{2} + d^2 \sin(\frac{\pi}{4} - \theta)$ are unchanged.
- Checks: `P21` (in the $X$ basis the observable is diagonal with entries $\pm 1$; its expectation equals $\sum_s (-1)^{\hat{\mu}(s)} \Delta(s)$ for the ML, trivial and parity decoders at $d = 2, 3$, equals $2P - 1$ for ML, and vanishes at $\pi/4$).

### Verifier
- 21/21 positive checks and 17/17 negative controls (`ALL_CHECKS_PASSED`), exit 0. A rerun is byte-identical to `check_output.txt`, and `python3 -O` exits 2. The verifier uses exact `Fraction`/integer arithmetic only.
