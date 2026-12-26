# PC-90847 Research, Self-Audit, and Verification Log

## 1. Runtime & Workflow Receipt

- **Workflow:** `rmpr4-alpha` runtime `4.0.0-alpha.5`
- **Manifest SHA-256:** `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`
- **Workspace:** `/workspace/yang-mills/rmpr4/pc90847/`
- **Target:** Physics Commons PC-90847 (Issue #5270), building strictly beyond accepted submission #7463 ($1.6105 \le m_2/m_1 \le 1.6233$).

## 2. Sources Opened & Verified

All references cited in `proof.md` and `issue_draft.md` were opened directly:
1. Physics Commons Issue #5270 (full problem statement and references).
2. Physics Commons Issue #7463 (accepted Lean 4 partial result $1.6105 \le m_2/m_1 \le 1.6233$ by Y. Chen).
3. `https://arxiv.org/abs/1707.02668` (Camia, Jiang, Newman, CPAM 2020 — exponential decay and $h^{8/15}$ mass scaling).
4. `https://arxiv.org/abs/1910.12742` (Camia, Jiang, Newman, JSP 2020 — Gaussian process and $K_h(s) = \int e^{-m|s|}\rho_h(dm)$).
5. `https://arxiv.org/abs/hep-th/0312119` (Delfino, J. Phys. A 2004 — integrable field theory of the Ising model in a magnetic field).
6. `https://arxiv.org/abs/1012.5407` (Borthwick, Garibaldi, Notices AMS 2011 — $E_8$ Lie algebra and mass spectrum).

## 3. Research Findings & Self-Audit Corrections

1. **Bipartite power-iteration catch:** Initial naive power iteration on $A_{E_8}$ failed to damp the $-\lambda_{\max}$ eigenvalue (since $A_{E_8}$ is bipartite). Shifting to $A_{E_8} + 3 I_8$ converged immediately to $\lambda = 2\cos(\pi/30) \approx 1.989043790737$ with residual $6.66 \times 10^{-16}$, and revealed the exact integer polynomial realization $Q_a(\lambda) \in \mathbb{Z}[\lambda]/(P_{30})$ for all eight masses.
2. **Exact spin-7 factorization & universal $2\cos(\pi/12)$ obstruction discovery:** Exact Chebyshev arithmetic revealed the complete factorization $F_7(y) = -7(y-1)^2(y^2-3y+1)(y^2-4y+1)$. Testing $F_{13}(y) \bmod (y^2 - 4y + 1)$ caught that $y^2 - 4y + 1$ divides $F_{13}(y)$ as well, leading to the general proof that $(y^2 - 4y + 1) \mid F_s(y)$ for **every** $s \equiv \pm 1 \pmod{6}$ (all eight $E_8$ exponents). This turned a potential false uniqueness claim into a deeper theorem: 2-particle mutual fusion alone cannot eliminate $2\cos(\pi/12)$, making #7463's enclosure $[1.6105, 1.6233]$ and the $S$-matrix self-bootstrap structurally complementary.
3. **Full degree-8 irreducibility audit:** Strengthened `P01` from degree-4 irreducibility of $R(t)$ to full degree-8 irreducibility of $P_{30}(\lambda) = R(\lambda^2)$ over $\mathbb{Q}$ (ruling out $P_{30}(x) = A(x)A(-x)$ via $c^2 - a^2 = 1$ with $a$ odd and $c^2 = 15 - a^2 \in \{14, 6\}$), and replaced `int(rem_sq ** 0.5)` with exact `math.isqrt(rem_sq)` so zero floating-point operations exist in any check.
4. **Dead-code removal:** Removed an unused stub `exact_det_poly` from `verify_certificate.py`.
5. **Residue sign audit:** Verified both analytically and via exact rational interval arithmetic (`P14`, `N11`) that $-i\operatorname{Res}_{\theta = i u_{11}^a} S_{11}(\theta) > 0$ at all three $s$-channel poles ($u = 2\pi/3, 2\pi/5, \pi/15$) and $< 0$ at the crossed $t$-channel poles.

## 4. Final Verification Record

- **Normal run:** `python3 -I -B verify_certificate.py` -> exit code `0`, `16/16` positive certificates passed, `12/12` adversarial negative controls passed, elapsed `26.137 ms`, final line `ALL_CHECKS_PASSED`. Verbatim output saved to `check_output.txt`.
- **Optimization guard run:** `python3 -I -B -O verify_certificate.py` -> exit code `2` (refuses to run with assertions disabled).
- **Deliverable hygiene:** Exactly 6 clean files in `/workspace/yang-mills/rmpr4/pc90847/` (`proof.md`, `verify_certificate.py`, `check_output.txt`, `RESULTS.md`, `log.md`, `issue_draft.md`); no scratch scripts, no `__pycache__`, no tabs, no guillemets.
