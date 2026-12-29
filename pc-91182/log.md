# RMPR Research and Verification Log — PC-91182

- **Runtime:** RMPR `4.0.0-alpha.5` (manifest `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).
- **Working project:** `/workspace/yang-mills/rmpr4/pc91182_work` (source policy: `literature_enabled`, no writes to `/workspace/rmpr/learned-bank`).
- **Deliverable directory:** `/workspace/yang-mills/rmpr4/pc91182` (exact 6-file package).

## Chronology

1. **Intake & Proposer Audit:** Read PC-91182 problem statement and proposer's 18-page note (`DelicateNorman/inertial-wave-triads`, commit `edae42e97b676734a0289e169ffebf11de9b9e5d`). Identified exact open frontier: unbounded $(m, n)$, reducible asymmetric Jacobi blocks $P_n^{(m-1,m+1)}(x)$ beyond $\ell = 128$, lack of degree selection rules on the Euler coupling $\mathcal{C}$, and unexploited 2-adic Newton polygon / pole-vs-zero asymmetry.
2. **Exploratory Factorization Scan:** Factored $P_n^{(m-1, m+1)}(x)$ via `python-flint` across fixed small $n \in [2, 12]$ up to $m = 5000$ ($n \le 5$), $m = 1500$ ($n \le 8$), $m = 500$ ($n \le 12$); confirmed $(15, 10, 5)$ is the sole split in this range, pointing strongly toward nonexistence.
3. **Discovery of Structural Selection Rules (Theorems 1 & 2):**
   - Observed pointwise exact gradient identity $(U_1 \cdot \nabla) U_2 = \frac{1}{m_1+m_2}\nabla(w^{m_1+m_2})$ and $U_2 \cdot (U_3 \cdot \nabla) U_1 = -\frac{m_1}{m_1+m_2} U_3 \cdot \nabla(w^{m_1+m_2})$ for same-sign planetary pairs (Theorem 2).
   - Generalized via polynomial Helmholtz--Leray projection on $B$ and skew-Hermiticity of $T = \mathbb{P}(e_z \times \cdot)$ to prove orthogonal degree-increment invariance of $\mathcal{W}_d = \mathcal{V}_d \ominus \mathcal{V}_{d-1}$ and the Strict Degree Triangle Inequality $\ell_i \le \ell_j + \ell_k - 2$, yielding $n_3 \le n_1 + n_2 - 2$ (Theorem 1). Verified symbolically on the tight $(3,3,4)$ triad and the even-parity triangle-violating $(3,3,6)$ triad.
4. **All-$m$ Irreducibility for $n = 2$ and $n = 3$ (Theorems 3 & 4):**
   - Reduced $n = 2$ reducibility to $E: y^2 = x^3 + 5x^2 + 4x$; proved $\operatorname{rank} E(\mathbb{Q}) = 0$ via 2-isogeny descent to $E': Y^2 = X^3 - 10X^2 + 9X$ ($D = -1, -3$ obstructed over $\mathbb{R}$; $D = 3$ obstructed mod 9) and $|E(\mathbb{Q})_{\mathrm{tors}}| = |E(\mathbb{F}_5)| = 8$.
   - Reduced $n = 3$ rational roots via $p \mid 3$ to four quartic discriminants; constructed four exact Runge consecutive-square sandwiches ($q_0 = 3, 3, 8, 10$) and completed finite check $1 \le q \le 9$.
   - Investigated $n = 4$ cubic resolvent; confirmed higher-genus Diophantine structure (degree 3 in $\ell$, degree 4 in $x$), marking a clean structural boundary.
5. **Unconditional Low-$n$ Exclusions & 2-Adic Sharpening (Theorems 5 & 6):**
   - Combined Theorems 1--4 to exclude 8 positive-order $(n_1, n_2)$ families and 7 one-axisymmetric $(n_2, n_3)$ families for all unbounded $m$ without external preprints.
   - Completed exact 2-adic Newton polygon classification of $B_{\ell, m}$, discovering the missed zero-exception class ($n$ even, $v_2(m) < v_2(n)$) and proving the sharpened Markov bound $\frac{1}{2}\sum_{i \in E_\infty} 1/d_i + \sum_{j \in E_0} 1/d_j \ge 1$.
6. **Independent Exact Certification & Hygiene:**
   - Authored standalone pure-Python stdlib verifier `verify_certificate.py` (zero floats, 95 exact checks including adversarial negative controls, fail-closed exit code 2 under `-O`).
   - Verified `python3 -I -B verify_certificate.py` exits `0`, `python3 -I -B -O verify_certificate.py` exits `2`, and confirmed zero tabs, zero guillemets, and exact 6-file package cleanliness.

## 2026-12-29 — Revision 2

Reviewed both points in the review by @Schuture on issue #12163. Runtime: RMPR 4.0.0-alpha.5; existing package, no new project initialised.

1. **Theorem 1:** Read Backus and Rieutord, arXiv:1606.02114v2, Sec. IV, Eqs. (35)--(41), and Ivers, Jackson and Winch (2015). Theorem 1 part 1 is credited to them as a known result. Also noted that Ivers, Jackson and Winch, Sec. 7, Eq. (7.3), already gives the third coupling inequality. The wording in entries 1 and 3 above is historical and does not claim priority.
2. **Theorem 6:** Checked Eq. (6) of the pinned Zhang--Cui note. For even $n$ and $v_2(m) < v_2(n)$, $m'$ is odd and $n'$ is even, giving the factor $x+1$ modulo 2. The statements in entry 5 and elsewhere that this case had been missed are withdrawn; entry 5 is retained only as history.
3. **Verification:** Ran `python3 verify_certificate.py`: 114/114 exact checks passed and 16/16 Revision 2 negative controls were rejected; `python3 -O verify_certificate.py` exited 2. Removed the `math` import by adding exact integer helpers.
