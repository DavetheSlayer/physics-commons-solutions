# Research & Verification Log — PC-91286 (Issue #11453)

- **Workflow:** `rmpr4-alpha` (runtime `4.0.0-alpha.5`, `manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).
- **Project directory:** `/workspace/yang-mills/rmpr4/pc91286_work/`; deliverable directory: `/workspace/yang-mills/rmpr4/pc91286/`.

## Trajectory

1. **Problem intake & baseline audit:**
   - Read the full PC-91286 / Issue #11453 problem statement and comments, and inspected the proposer's pinned `proof.md` (Zhang & Cui, commit `a1c996024082e53cfbc2af6badb0cf29043c1bf1`).
   - Identified the exact baseline bounds: $\mathcal{C} \in [\Gamma^{-1}, b_*^{-1}] = [8.49018701\ldots, 33.71259722\ldots]$ and the budget-dependent prefix-memory constant $d_* \in [0.0010969278, 0.0010969279]$.

2. **Upper-bound mechanism & spherical-function analysis:**
   - Analyzed generalized zonal spherical functionals $\Psi_\alpha(P) = \frac{1}{\pi}\int_0^\pi \|P e_u\|^{-2\alpha}\, du$ on $SL(2, \mathbb{R})$ and proved $\Psi_\alpha(P) = \Psi_{1-\alpha}(P) \ge \Psi_{1/2}(P) = \sqrt{T}/\mathrm{AGM}(1, \sqrt{T}) \ge \sqrt{T}$ (Theorem 3), establishing that $\alpha = 1/2$ is uniquely optimal among spherical functionals and has a hard floor $2/\Gamma \approx 16.980374$.
   - Discovered that replacing single-jump averaging by **scaled-block double averaging** over both spacer length $\ell$ and cell-replication scale $k$ in $\{L_j, \dots, 2L_j - 1\}$ yields $\mathcal{C} \le J_0 / (-\log \bar{\Psi}(W))$ for any finite word $W$ starting and ending in type $2$ (Theorem 1).
   - Discovered algebraically that 4-jump words with runs $(a, b, a+b)$ ($a \ne b$) cancel the $z^{a+b}$ term in $A_4(z)$ (reducing $\|A_4 - 1\|_{L^2}^2$ from $487/6561$ to $325/6561$, Theorem 4b), immediately explaining why $W_4 = 221222$ beats $\Lambda^4$.
   - Used greedy search with anti-aliasing verification ($M = 16384$ vs $65536$) to discover compact multi-jump witnesses $W_{16}$ ($J_0 = 16, d = 69$) and $W_{20}$ ($J_0 = 20, d = 97$), catching and eliminating grid-aliasing artifacts encountered when $N \gtrsim M$.

3. **Lower-bound sharpening & $H^2$-barrier discovery:**
   - Inspected every loss in the proposer's Theorem A: discovered that half the conjugated run-damping matrices $H_{i-1}^{-1} Z_i H_{i-1}$ equal $Z_i$ (operator norm $1$), while the other half $D_+^{-1} \mathrm{diag}(1, 1-\delta) D_+$ satisfy the exact algebraic bound $\|M(\delta)\|_{\mathrm{op}} \le 1 + \delta/4$ (replacing $1 + 2\delta$).
   - Combined this with exact parity-coupled first-row norm $\|e_1^T D_+\|_2 = \sqrt{5}/2$ and the Schur-optimal Gram bound with $r_j = 1 - \alpha \beta^{-j}$ to prove Theorem 2, improving $d_*$ by $36.145\times$ at $\beta = 2, \alpha = 4/5$ (and $72.289\times$ at $\beta = 4, \alpha = 4/5$).
   - Constructed the explicit outer function $f_{N,\epsilon}(z) = (1 - (1-1/N)z)^{-(1+\epsilon)/2}$ (Theorem 4a) to prove that no purely real-axis $H^2$ Carleson argument can yield a $C$-independent lower bound $\mathcal{C} > 1/\Gamma$.

4. **Zero-float exact verification:**
   - Implemented `verify_certificate.py` using pure-Python stdlib integer / `fractions.Fraction` / 96-bit outward-rounded dyadic rational interval arithmetic (zero floats, zero third-party imports, fail-closed under `-O`).
   - Verified 246/246 exact checks and 6/6 adversarial negative controls in ~2.4s CPU (`python3 -I -B verify_certificate.py`, exit `0`; `-O` exit `2`).
