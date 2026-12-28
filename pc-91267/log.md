# RMPR 4.0.0-alpha.5 Research and Verification Log — PC-91267

## 1. Startup Receipt
- **Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Project workspace:** `/workspace/yang-mills/rmpr4/pc91267_work/`
- **Deliverable directory:** `/workspace/yang-mills/rmpr4/pc91267/`
- **Effective source policy:** `literature_enabled` (trusted owner defaults); learned-bank untouched.
- **Primary sources inspected:** Issue #11387 problem statement and Zhang--Cui `proof.md` (commit `8380ea26cc2b38c929058cc7cd112d8ae200e705`).

## 2. Research Trajectory

### Phase 1: Problem Intake & 1D/2D Autocorrelation Probing
- Inspected the proposer's reduction from $I_f = I_{\tilde{f}}$ on $(0, \infty)^2$ to the 2D finite autocorrelation problem $W W^* = \widetilde{W} \widetilde{W}^* = P$ for $W = \sum_{\ell=1}^m \sqrt{a_\ell}\,\delta_{(a_\ell, x_\ell)}$ ($a_\ell > 0$, distinct $x_\ell$).
- Probed 1D autocorrelation + 2D origin-mass ($P(0,0) = \sum m_a a$) invariants:
  - Degree-2 arithmetic progression ($A < M < B$, $M = (A+B)/2$): found 1,438 1D autocorrelation collisions for $m_k < 15$, of which **0** preserved $\sum m_a a$. Proved this unconditionally via the exact algebraic identity $\Delta_{\text{origin}} = -k(q-1)[p(\sqrt{M}-\sqrt{A}) + (\sqrt{B}-\sqrt{M})] \neq 0$.
  - Discovered the exact 1D + origin-mass non-uniqueness witness on $\{1, 16, 49, 64\}$ ($m = 41$ vs. $\tilde{m} = 26$, origin mass $488$), and proved it fails to lift to 2D because of the leading $w$-coefficient obstruction $l = 7 \neq 32 = h$ on slice $z^{48}$ (Theorem 5a).

### Phase 2: Structural 2D Breakthroughs
- **Two-Level Uniqueness (Theorem 3a):** Factored $H_B H_A^* = \widetilde{H}_B \widetilde{H}_A^*$ in the UFD $\mathbb{C}[\Gamma_w]$ as $H_B = UV, H_A^* = XY, \widetilde{H}_B = UX, \widetilde{H}_A^* = VY$, obtaining $(XX^* - VV^*)(AYY^* - BUU^*) = 0$; ruled out the second branch via leading $w$-coefficient $B \neq A$ of $B|H_B|^2 = A|\widetilde{H}_A|^2$.
- **Arithmetic $1/3$--$2/3$ Three-Level Uniqueness (Theorem 3d):** Used Descartes' rule of signs to classify all autocorrelation-preserving realizations of $W_1(z) = c_0 + c_2 z^2 + c_3 z^3$ and $W_2(z) = c_0 + c_1 z + c_3 z^3$, then ruled out all nontrivial reflections via strict concavity of $\sqrt{x}$ ($\Delta_1 > \Delta_2 > \Delta_3 > 0$) and the exact factorization $(1 - rt)(r(s_2-s_0) + (s_3-s_1))$. Combined with Cases 3a--3c, this completed **Theorem 3** (all $|S(W)| \le 3$, arbitrary multiplicities).
- **Convex-Hull Antipodal Vertices & Unique $x$-Endpoint Peeling (Corollary 1.1 & Theorem 2):** Observed that $x_1 < \dots < x_m$ are always simple in the second coordinate, yielding deterministic $x$-direction peeling whenever $a_1 \neq a_m$ do not recur in the interior — resolving arbitrarily repeated global $\min/\max$ inverse slopes.
- **Known-Endpoints Unique Peeling (Theorem 1):** Proved that knowing $(H_A, H_B)$ uniquely determines the entire 2D measure $W$ via leading $w$-atom peeling using $0 < l < h < l + h$, for arbitrary $m$ and arbitrary $m_A, m_B \ge 1$.
- **Complete 10-Crossing Theorem (Theorem 4):** Combined Theorems 1 and 3 with exact elimination of all 6 subcases of the 4-level $m = 5$ patterns $(2,1,1,1)$ and $(1,1,1,2)$ (including the gap-$s$ vs. gap-$2s$ support obstruction on slice $z^{c_1-A}$ and the $\{l, 2l\}$ weight-parity obstruction at $c_2 - A = B - c_1$).
- **UFD Factor-Degree Obstructions (Theorem 5b):** Proved $\deg_z(F) = 0$, $\deg_z(G) = 0$ (via Parseval on $\mathbb{T}^r$ and the exact $\ell^2/\ell^1$ lock ratio), and $|\operatorname{supp}_z(F)| = |\operatorname{supp}_z(G)| = 2$ (via $\alpha_+ \alpha_- \gamma_+ \gamma_- = A = A + \delta$) all force $\pi_1 \widetilde{W} = \pi_1 W$.

### Phase 3: Exact Verification & Adversarial Self-Audit
- Audited every proof step (including the $\delta > \gamma$ case of Theorem 5b and complex-coefficient validity of $\|F_a^* G\|_{\ell^2} = \|F_a G\|_{\ell^2}$).
- Built standalone pure-Python stdlib verifier `verify_certificate.py` with exact $\mathbb{Q}(\sqrt{s})$ algebraic arithmetic and 96-bit outward-rounded dyadic rational intervals (zero floating-point operations).
- Initial negative control NC3 caught a witness ordering subtlety (`[(1,0),(4,2),(4,5)]` peels via $X=3$ before reaching $d=a_m-a_1$); updated NC3 to `[(1,0),(4,3),(4,5)]` where the largest interior $x$-lag is $X=3$ with $d = a_m - a_1 = 3$, confirming exact ambiguity detection.
- Final run: **1,808 theorem checks + 10 adversarial negative controls = 1,818 exact checks** passed (`exit 0` under `python3 -I -B`; fail-closed `exit 2` under `python3 -I -B -O`).
