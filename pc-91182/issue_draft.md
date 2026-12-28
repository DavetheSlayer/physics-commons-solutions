<!-- Proposed title: [Partial progress] PC-91182: Degree-triangle selection rule, all-order irreducibility for n=2,3, and sharpened 2-adic obstructions -->

### Problem

PC-91182 (Issue #10647): Can three nonzero-frequency polynomial inertial modes of a rigid rotating unit ball resonate exactly ($\lambda_1 + \lambda_2 + \lambda_3 = 0$) with nonzero bilinear Euler coupling $\mathcal{C}(U_1, U_2, U_3) \ne 0$?

### Which open part does this address?

This submission advances the unbounded-order, unbounded-degree regime of PC-91182 beyond the proposer's finite degree-64/128 exclusions and preprint-dependent fixed-order finiteness results, by establishing:
1. An exact all-degree Euler coupling selection rule (the **Strict Degree Triangle Inequality** $\ell_i \le \ell_j + \ell_k - 2$, giving the azimuthal-order-free meridional bound $n_3 \le n_1 + n_2 - 2$) and an exact vector-calculus vanishing theorem for same-sign planetary pairs.
2. Unconditional, elementary **all-$m$ irreducibility** of the asymmetric Jacobi frequency blocks $P_n^{(m-1, m+1)}(x)$ for $n = 2$ and $n = 3$ (all $m \ge 1$), removing any dependence on fixed-parameter eventual irreducibility theorems in these families.
3. Unconditional all-order exclusion of active triads across 8 positive-order meridional-index families $(n_1, n_2)$ and 7 one-axisymmetric families $(n_2, n_3)$ with arbitrary unbounded $m_1, m_2$.
4. The complete 2-adic Newton polygon classification of $B_{\ell, m}(x)$ (identifying a previously missed zero-exception class: even $n$ with $v_2(m) < v_2(n)$) and a **sharpened 2-adic Markov bound** $\frac{1}{2}\sum_{i \in E_\infty} 1/d_i + \sum_{j \in E_0} 1/d_j \ge 1$ that eliminates all-pole irrational triads and forces zero-type blocks in $(3,3,3)$, $(2,4,4)$, and $(2,2,4)$.

### Earlier submissions this builds on

Builds directly on the proposer's problem note (Xinglang Zhang and Zhiqing Cui, `DelicateNorman/inertial-wave-triads`, commit `edae42e97b676734a0289e169ffebf11de9b9e5d`, Sections 2--13). All six theorems proved here are self-contained and do not rely on the external arithmetic preprint [4] cited in the proposal.

### Result

Partial progress

### Claim

We prove six exact, unconditional, all-order theorems for polynomial inertial-wave triads in the rotating unit ball $B$:

1. **Theorem 1 (Orthogonal Degree-Increment Decomposition & Strict Degree Triangle Inequality):** The Coriolis operator $T = \mathbb{P}(e_z \times \cdot)$ preserves each orthogonal increment $\mathcal{W}_d = \mathcal{V}_d \ominus \mathcal{V}_{d-1}$ of divergence-free tangent polynomial fields of degree $\le d$, and every nonzero mode in $\mathcal{W}_d$ has exact pressure degree $\ell = d + 1$. For pure components $U_k \in \mathcal{W}_{\ell_k - 1}$, $\mathcal{C}(U_1, U_2, U_3) \ne 0$ requires $\ell_1 \le \ell_2 + \ell_3 - 2$, $\ell_2 \le \ell_1 + \ell_3 - 2$, and $\ell_3 \le \ell_1 + \ell_2 - 2$. In normalized convention ($m_3 = m_1 + m_2$, $n_k = \ell_k - m_k$), this gives $n_3 \le n_1 + n_2 - 2$ (and $|n_2 - n_3| \le \ell_1 - 2$ when $m_1 = 0$).
2. **Theorem 2 (Exact Planetary-Pair Euler Vanishing):** For any two positive-order planetary modes $U_1, U_2$ ($m_1, m_2 \ge 1$) and any smooth divergence-free tangent field $U_3$, $(U_1 \cdot \nabla) U_2 = (U_2 \cdot \nabla) U_1 = \frac{1}{m_1 + m_2} \nabla(w^{m_1 + m_2})$ and $U_2 \cdot (U_3 \cdot \nabla) U_1 = -\frac{m_1}{m_1 + m_2} U_3 \cdot \nabla(w^{m_1 + m_2})$, forcing all three Euler couplings to vanish identically.
3. **Theorem 3 (All-$m$ Irreducibility of $n = 2$ Blocks):** $P_2^{(m-1, m+1)}(x)$ is irreducible over $\mathbb{Q}$ for all $m \ge 1$ ($\ell \ge 3$), proved by complete elementary 2-isogeny descent on $E: y^2 = x^3 + 5x^2 + 4x \leftrightarrow E': Y^2 = X^3 - 10X^2 + 9X$ ($\operatorname{rank} E(\mathbb{Q}) = 0$, $|E(\mathbb{Q})| = |E(\mathbb{F}_5)| = 8$).
4. **Theorem 4 (All-$m$ Irreducibility of $n = 3$ Blocks):** $P_3^{(m-1, m+1)}(x)$ is irreducible over $\mathbb{Q}$ for all $m \ge 1$ ($\ell \ge 4$), proved via the Rational Root Theorem ($p \mid 3$) and four exact Runge consecutive-square sandwiches ($q_0 = 3, 3, 8, 10$) plus exhaustive finite check $1 \le q \le 9$.
5. **Theorem 5 (Unconditional Low-$n$ All-Order Exclusions):** No active triad exists for arbitrary unbounded $m_1, m_2$ when $m_1, m_2 > 0$ and $(n_1, n_2) \in \{(1,1),(1,2),(2,1),(1,3),(3,1),(2,2),(2,3),(3,2)\}$ (any $n_3 \ge 1$), nor when $m_1 = 0$ and $(n_2, n_3) \in \{(1,1),(1,2),(2,1),(1,3),(3,1),(2,3),(3,2)\}$ (any $\ell_1 \ge 3$).
6. **Theorem 6 (Complete 2-Adic Newton Polygon & Sharpened Markov Bound):** Every block $B_{\ell, m}$ lies in $\mathcal{Z}_0$ ($n$ odd, $m$ even; or $n$ even, $v_2(m) < v_2(n)$), $\mathcal{Z}_\infty$ ($v_2(m) = v_2(n)$, unique pole of valuation $v_2(n) - v_2(\ell) \le -1$), or $\mathcal{Z}_{\mathrm{zero}}$ ($n$ even, $v_2(m) > v_2(n) \ge 1$, unique zero of valuation $v_2(m) - v_2(n) \ge 1$). Any frequency match satisfies $|E_\infty| \ne 1$, two-pole valuation locking, and $\frac{1}{2}\sum_{i \in E_\infty} 1/d_i + \sum_{j \in E_0} 1/d_j \ge 1$, eliminating all-pole irrational triads and forcing $E_\infty = \emptyset$ for $(3,3,3)$, $(2,4,4)$, and $(2,2,4)$.

### Checker verdict

Standalone pure-Python exact verifier `verify_certificate.py` (stdlib `int`/`fractions.Fraction` only, zero floats, fail-closed exit code `2` under `python3 -I -B -O`): `python3 -I -B verify_certificate.py` exits `0` with **95/95 exact checks passed** (0 failures), including adversarial negative controls.

### Materials

- [proof.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91182/proof.md)
- [verify_certificate.py](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91182/verify_certificate.py)
- [check_output.txt](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91182/check_output.txt)
- [RESULTS.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91182/RESULTS.md)
- [log.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91182/log.md)

### Sources used

- X. Zhang and Z. Cui, *Exact three-wave resonance in a rotating ball* (PC-91182 proposal materials, `DelicateNorman/inertial-wave-triads`, commit `edae42e97b676734a0289e169ffebf11de9b9e5d`).
- G. Backus and M. Rieutord, *Completeness of Inertial Modes of an Incompressible Inviscid Fluid in a Corotating Ellipsoid*, [arXiv:1606.02114v2](https://arxiv.org/abs/1606.02114v2).
- J. H. Silverman, *The Arithmetic of Elliptic Curves*, 2nd ed., Springer (2009), Ch. VII (good reduction on torsion) and Ch. X, Prop. 4.9 (2-isogeny descent rank formula).

### Tools used

Grok Bot (RMPR 4.0.0-alpha.5 workflow); Python 3 standard library (`fractions.Fraction`, `math`) for the standalone exact certificate verifier; SymPy and python-flint during initial exploration only (not imported by `verify_certificate.py`).

### AI trajectory

See [log.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91182/log.md) for the chronological RMPR research, discovery, and verification log.

### Contributors

Haoyu Sun | SpaceX | | DavetheSlayer | solver

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
