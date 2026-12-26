# RMPR 4.0.0-alpha.5 Research and Hostile Self-Audit Log — PC-90898

- **Runtime identity:** `rmpr4-alpha` `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Project directory:** `/workspace/yang-mills/rmpr4/pc90898/`
- **Target problem:** Physics Commons PC-90898 ([Issue #7729](https://github.com/OpenRSI-Foundation/physics-commons/issues/7729)), Kim, Lee, and Seo (2026, arXiv:2609.18885v1, Remark 2.6, eq. (2.7)).
- **Date:** 2026-12-25 (America/Chicago)

## 1. Primary Source Verification

1. Opened and inspected the full problem statement in `/workspace/yang-mills/rmpr4/pc-90898_problem.md`.
   - **Critical model-rule check:** Verified that PC-90898 concerns the **directional** facilitated exclusion process (FEP) with generator
     $$\mathcal{L}_N f(\eta) = \sum_{\mathbf{x} \in \mathbb{T}_N^d} \sum_{\mathbf{v} \in \mathcal{V}} \eta(\mathbf{x}-\mathbf{v})\eta(\mathbf{x})(1-\eta(\mathbf{x}+\mathbf{v}))(f(\eta^{\mathbf{x},\mathbf{x}+\mathbf{v}})-f(\eta)),$$
     not isotropic facilitation.
2. Directly opened and inspected primary literature:
   - S. Kim, S. Lee, and I. Seo, *Facilitated Exclusion Process in Higher Dimensions: Recurrent Structure and Transient Dynamics*, `https://arxiv.org/abs/2609.18885` and `https://arxiv.org/html/2609.18885v1` (Sections 1, 2, 3, 5, and References). Confirmed that Theorem 2.5 / Theorem 5.1 only covers $\rho \in (1/2, 3/4)$ and even $N$, leaving $[3/4, 1 - 2^{-d})$ for $d \ge 3$ and all odd $N$ completely open even at the $\Omega(N/\log N)$ scale.
   - O. Blondel, C. Erignoux, S. Kim, and S. Lee, *Sharp freezing time estimates for the subcritical Facilitated Exclusion Process*, `https://arxiv.org/abs/2606.15233`.

## 2. Discovery and Proof Trajectory

1. **Closing the $[3/4, 1-2^{-d})$ gap in Kim–Lee–Seo Theorem 2.5 (Theorem 1):**
   - Diagnosed why Kim–Lee–Seo Lemma 5.4 stopped at $\rho < 3/4$: they only emptied the 2D-slice sublattice $\mathbb{H}_2 = \{x_1, x_2 \text{ even}\}$ (density $1/4$).
   - Replaced $\mathbb{H}_2$ by the full $d$-dimensional even sublattice $\mathbb{H}_d = \{x_1, \dots, x_d \text{ all even}\}$ (density $2^{-d}$) and constructed the $2^{d-1}$-hypercube reverse-cascade on disjoint blocks $B_{\mathbf{i}} = \prod_{m=2}^d \{2i_m, 2i_m+1\}$.
   - **Hostile self-audit of the cascade:** Checked that all $2r$ lines $\mathbf{v}_1, \dots, \mathbf{v}_r, \mathbf{f}_1, \dots, \mathbf{f}_r$ are pairwise distinct and distinct from $\mathbf{v}_0 = \mathbf{y}_{\mathbf{0}}$ (requiring $N \ge 4$ even so $2i_m - 1 \notin \{2i_m, 2i_m+1\} \pmod N$), that no facilitator $\mathbf{f}_j$ is ever a $\mathbf{0}$-line of any block (since its $m_j$-th coordinate is odd), and that intermediate lines $\mathbf{v}_1, \dots, \mathbf{v}_{r-1}$ are identically restored after each reverse cascade. Tested constructively on $\mathbb{T}_4^3$ ($\rho = 3/4$ and sharp $\rho = 7/8$) and $\mathbb{T}_4^4$ ($\rho = 3/4$ and sharp $\rho = 15/16$).
   - Combined Theorem 1(a) with Kim–Lee–Seo's graphical localization and greedy-coloring Hoeffding bound (Lemmas 5.6–5.7) to obtain $\mathbb{P}_{\nu_\rho}^N(\tau_{\mathrm{tr}}^N \le c_{d,\rho} N/\log N) \le N^{-4} + 2N^{-3}$ throughout $(1/2, 1 - 2^{-d})$ for every $d \ge 2$ and even $N$.

2. **Attempt on odd $N$ -> Discovery of the $2^d$-cube persistent-occupancy obstruction (Theorem 2):**
   - Initially attempted to extend Theorem 1 to odd $N$ via the closed odd-torus sublattice $\mathbb{H}_d^{\mathrm{odd}} = \{0, 2, \dots, N-1\}^d$ (proved closed under $\mathcal{L}_N$).
   - **Hostile self-audit caught a genuine topological obstruction:** When attempting to drain both $y = 0$ and $y = N-1$ on an odd torus, the $2^d$-cube $\{N-1, 0\}^d \subseteq \mathbb{H}_d^{\mathrm{odd}}$ can **never** be emptied once it contains at least one particle!
   - Generalized this into Theorem 2: **every** unit $2^d$-cube $Q(\mathbf{a})$ is persistently occupied under $\mathcal{L}_N$ (for all $d \ge 1, N \ge 3$), the empty-cube count $M_0(\eta_t^N)$ is a deterministic monotone non-increasing Lyapunov functional, and $\Lambda_N^{(d,\mathrm{odd})}$ is strictly unreachable from $\mathcal{O}_{\{N-1,0\}^d}$ (probability $1 - (1-\rho)^{2^d}$). Confirmed directionality is essential (`N05`).

3. **Absorbing-state characterization, sharp $K_{\max}^{\mathrm{abs}}$, and volume-exponential entropy (Theorems 3–4):**
   - Proved the exact 1D-line characterization of $\Sigma_N^{\mathrm{abs}}$ across all $d$ axes, yielding a 5-line inductive proof of the sharp threshold $K_{\max}^{\mathrm{abs}}(N, d) = N^d - \lceil N/2 \rceil^d$.
   - Derived the exact transfer-matrix formula $p_{\mathrm{abs}}^{(1)}(N, \rho) = \rho^N + \operatorname{Tr}(T_\rho^N)$, the exact crossover at $\rho = 2/3$, and the volume-exponential bound $\nu_\rho^N(\Sigma_N^{\mathrm{abs}}) \le e^{-c_{\mathrm{abs}}(\rho) N^d + o(N^d)}$.

4. **Exact finite-torus Markov-chain analysis on $\mathbb{T}_3^2$ and $\mathbb{T}_4^2$ (Theorems 5–6):**
   - Exhaustive Tarjan SCC analysis of $\mathbb{T}_3^2$ revealed $\Sigma_3^{\mathrm{tr}} = \emptyset$ across all sectors, leading to Theorem 5(a): $\mathcal{L}_3$ is globally symmetric on $\mathbb{T}_3^d$ for every $d \ge 1$ because $2 \equiv -1 \pmod 3$.
   - Exhaustive analysis of $\mathbb{T}_4^2$ ($65{,}536$ states) revealed that $\Sigma_{4,13}$ and $\Sigma_{4,14}$ are **strictly non-reversible** even though each is a unique active recurrent class. Solving the 5-orbit lumped generator on $\Sigma_{4,14}$ over $\mathbb{Q}$ yielded the exact NESS $\pi_{\mathrm{orb}} = (2/13, 3/13, 3/13, 4/13, 1/13)$, $\pi_{\max}/\pi_{\min} = 3$, and circulating current $J = 4/13$.
   - Solved the $\mathrm{Aut}(\mathbb{T}_4^2)$-lumped hitting-time linear systems $(-\mathcal{L}_{TT})\tau = \mathbf{1}$ exactly over $\mathbb{Q}$ for $K = 8, 9, 10, 11, 12$ with zero residual.

5. **Exact Conditional Reduction Theorem (Theorem 7):**
   - Isolated the exact algebraic reason Theorem 1(b) stalls at $t < N/(96 d e)$ (the ballistic light cone $4 r_N(t) < N$) and proved that even-$N$ confirmation of the Kim–Lee–Seo conjecture reduces to a **single-time marginal** bound $\mathbb{P}_{\nu_\rho}^N(\eta_{T_N}^N \notin \mathcal{D}_N(d)) \to 0$ at $T_N = e^{c N^d}$.

## 3. Hostile Verification Summary

- Wrote pure-stdlib `verify_certificate.py` with zero floating-point arithmetic in pass/fail logic and a `__debug__` guard exiting with code `2` under `-O`.
- Fixed two backslash escape warnings in print strings so `stderr` is completely empty.
- Verified: `python3 -I -B verify_certificate.py` exits `0` with **18/18 positive certificates PASSED** and **12/12 adversarial negative controls PASSED**; `python3 -I -B -O verify_certificate.py` exits `2`.
- Verified no overclaiming: all results are honestly classified as **Partial progress**, with the full volume-exponential $e^{c N^d}$ scale and odd-$N$ super-poly-logarithmic bound explicitly left open.
