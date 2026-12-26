# PC-90897 Research, Self-Audit, and Verification Log

## 1. Runtime & Workflow Receipt

- **Workflow:** `rmpr4-alpha` runtime `4.0.0-alpha.5`
- **Manifest SHA-256:** `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`
- **Workspace:** `/workspace/yang-mills/rmpr4/pc90897/`
- **Target:** Physics Commons PC-90897 (Issue #7785), square-lattice spin-$1/2$ antiferromagnet with four-spin ring exchange $J_c$ at coupling sets A, B, and C.

## 2. Sources Opened & Verified

All references cited in `proof.md` and `issue_draft.md` were opened and verified directly during this session:
1. Physics Commons Issue #7785 (`/workspace/yang-mills/rmpr4/pc-90897_problem.md`, full problem statement, coupling sets, and ED/spin-wave tables).
2. Proposer's pinned `spinwave.py` (`https://github.com/wjw12/openrsi-ring-exchange-stiffness/tree/73530fb6351e698c9f3d4673efc6641dc3f5536e`) — verified exact normalization of $b_0, d_2, D, \rho_s, c$.
3. `https://arxiv.org/abs/1203.2598` (Majumdar, Furton, Uhrig, PRB 85, 144420, 2012).
4. `https://arxiv.org/abs/cond-mat/9410090` (Einarsson and Schulz, PRB 51, 6151, 1995 — direct spin-stiffness twist calculation).
5. `https://arxiv.org/abs/1812.04277` (Larsen et al., PRB 99, 054432, 2019 — exact diagonalization with ring exchange).
6. `https://arxiv.org/abs/1011.6205` (Jiang and Wiese, PRB 83, 155120, 2011 — QMC NN benchmark).
7. `https://arxiv.org/abs/1505.02535` (Sen, Suwa, Sandvik, PRB 92, 195145, 2015 — QMC velocity benchmark).
8. `https://arxiv.org/abs/cond-mat/9402061` (Schulz, Ziman, Poilblanc, J. Phys. I France 1996 — ED extrapolation).
9. `https://arxiv.org/abs/1506.00773` (Rutonjski, Pavkov-Hrvojević, Berović, IJMPB 2016 — self-consistent spin waves with cyclic exchange).
10. `https://arxiv.org/abs/2601.20189` (Sandvik, JSTAT 2026 — high-precision NN Heisenberg parameters).
11. Crossref bibliographic records for `10.1103/PhysRevLett.86.5377` (Coldea et al., 2001) and `10.1103/PhysRevB.66.100403` (Katanin and Kampf, 2002).

## 3. Research Findings & Hostile Self-Audit Corrections

1. **Exact classical decoupling catch:** Computing $\mathcal{R}_\square(\theta)$ under a planar twist along $x$ revealed the exact cancellation $\mathcal{R}_\square(\theta) = S^4(\cos^2\theta + 1 - \cos^2\theta) \equiv S^4$, proving $\rho_{s,\mathrm{cl}} = \frac{1}{4}(J - 2J' - 4J'')$ is completely independent of $J_c$ (matching `spinwave.py`) while $\chi_{\perp,\mathrm{cl}}^{-1} = 8(J - \frac{1}{2}J_c)$ absorbs the entire classical effect of $J_c$ on $c_{\mathrm{cl}}$.
2. **Exact minimal polynomial of $\mathcal{R}_\square''(0)$ audit:** An initial guess that $\mathcal{R}_\square''(0)$ might satisfy $x(x^2 - 1/16) = 0$ or $x(x^2 - 1/4) = 0$ was rejected by exact $16\times 16$ matrix arithmetic; computing $\operatorname{Tr}((\mathcal{R}_\square''(0))^2) = 1/2$ and $\operatorname{Tr}((\mathcal{R}_\square''(0))^4) = 3/64$ immediately uncovered the exact degree-5 minimal polynomial $x(x^2 - 1/16)(x^2 - 1/8) = 0$ with spectrum $\{\pm \frac{1}{2\sqrt{2}}, \pm \frac{1}{4}, 0\}$ and multiplicities $(1, 2, 10, 2, 1)$, and confirmed $\langle \mathcal{R}_\square''(0)\rangle_{S=0,(1,1)} = -1/4 < 0$ (quantum stiffness reduction) vs $0$ in the quantum Néel state.
3. **Exact Anderson plaquette singlet–triplet crossing:** Diagonalizing $h_\square = \frac{J}{2}E_\square + J' D_\square + J_c \mathcal{R}_\square$ across all 6 sectors uncovered the exact crossing $J_c = \frac{2}{5}J$: Set A ($0.22 J$) lies in the singlet sector while Sets B ($0.42 J$) and C ($0.41 J$) cross into the triplet sector $(1, (1,1))$. Using the exact 3-site-chain crossing $\alpha^* = 2J''/J$ strictly tightened Set B's lower bound from $-2739/4000$ (coarse grid $\alpha = 1/25$) to $-547/800 = -2735/4000$ at $\alpha^* = 21/500$.
4. **Global Brillouin-zone LSWT stability:** Rewriting $a_{\mathbf{k}} - b_{\mathbf{k}}$ in $(u, v) = (1 - \cos k_x, 1 - \cos k_y)$ produced a 4-line exact convex-combination proof that $b_0 > 0, D > 0$ are both necessary and sufficient for global Brillouin-zone positivity $\omega_{\mathbf{k}}^2 \ge \min(D, b_0)^2 s(4-s)$ for all $J'' \ge 0$.
5. **Source hygiene audit:** arXiv guesses `cond-mat/0101283` and `cond-mat/0207268` pointed to unrelated papers and were discarded immediately; Crossref for Bao et al. (2025) returned HTTP 429, so Bao et al. (2025) is referenced only via Issue #7785 and excluded from independently opened sources.
6. **Scope discipline:** We do not claim a 2% thermodynamic-limit value for $c, \rho_s$, or $m$ at Sets A, B, or C; all claims are scoped strictly to the five unconditional theorems and the Exact Conditional Reduction Theorem.

## 4. Final Verification Record

- **Normal run:** `python3 -I -B verify_certificate.py` -> exit code `0`, `18/18` positive certificates passed, `12/12` adversarial negative controls passed, elapsed `104.769 ms`, final line `ALL_CHECKS_PASSED`. Verbatim output saved to `check_output.txt`.
- **Optimized guard run:** `python3 -I -B -O verify_certificate.py` -> exit code `2` (refused via `if not __debug__`).
