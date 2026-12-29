# Results Summary — PC-91182

**Status:** Partial progress (6 unconditional, all-order exact theorems + standalone pure-Python exact certificate verifier). Theorem 1 part 1 and the modulo-2 reduction underlying Theorem 6 are known results, credited below; the remaining parts build on them.

## Proved Theorems

1. **Theorem 1 (Orthogonal Degree-Increment Decomposition & Strict Degree Triangle Inequality):**
   Every polynomial inertial mode decomposes uniquely into orthogonal components $U^{(d)} \in \mathcal{W}_d = \mathcal{V}_d \ominus \mathcal{V}_{d-1}$ of exact velocity degree $d$ and exact pressure degree $\ell = d + 1$. For any three pure components, nonzero bilinear Euler coupling $\mathcal{C}(U_1, U_2, U_3) \ne 0$ requires the strict triangle inequalities
   $$\ell_1 \le \ell_2 + \ell_3 - 2, \qquad \ell_2 \le \ell_1 + \ell_3 - 2, \qquad \ell_3 \le \ell_1 + \ell_2 - 2.$$
   The orthogonal degree-increment decomposition is a **known result**: Backus and Rieutord, arXiv:1606.02114v2, Sec. IV, Eqs. (35)--(41); invariance in the sphere was also proved by Ivers, Jackson and Winch, J. Fluid Mech. 2015, [doi:10.1017/jfm.2015.27](https://doi.org/10.1017/jfm.2015.27), Theorems 6.3 and 6.4. The inequality $\ell_3 \le \ell_1 + \ell_2 - 2$ also follows from the vanishing of advective integrals stated by Ivers, Jackson and Winch (2015), Sec. 7, Eq. (7.3). Building on this known decomposition, the present package writes out the other two degree inequalities by integration by parts and rewrites the three inequalities in terms of meridional indices (Theorem 1, parts 2--3), for use in the triad exclusions.
   In normalized convention ($m_1, m_2 > 0$, $m_3 = m_1 + m_2$, $n_k = \ell_k - m_k$), this eliminates $m_k$ completely to give $n_3 \le n_1 + n_2 - 2$ (and $|n_2 - n_3| \le \ell_1 - 2$ for $m_1 = 0$).

2. **Theorem 2 (Exact Planetary-Pair Euler Vanishing):**
   For any two positive-order planetary modes $U_1, U_2$ ($m_1, m_2 \ge 1$) and any smooth incompressible tangent field $U_3$, $(U_1 \cdot \nabla) U_2 = (U_2 \cdot \nabla) U_1 = \frac{1}{m_1 + m_2} \nabla(w^{m_1 + m_2})$ and $U_2 \cdot (U_3 \cdot \nabla) U_1 = -\frac{m_1}{m_1 + m_2} U_3 \cdot \nabla(w^{m_1 + m_2})$, so all three Euler couplings vanish identically.

3. **Theorem 3 (Unconditional All-$m$ Irreducibility of $n = 2$ Blocks):**
   $P_2^{(m-1, m+1)}(x)$ is irreducible over $\mathbb{Q}$ for all $m \ge 1$ ($\ell = m + 2 \ge 3$). Proved via complete elementary 2-isogeny descent on $E: y^2 = x^3 + 5x^2 + 4x \leftrightarrow E': Y^2 = X^3 - 10X^2 + 9X$ showing $|\operatorname{im}(\alpha_E)| = 4$, $|\operatorname{im}(\alpha_{E'})| = 1$ (real obstructions at $D = -1, -3$; mod-9 obstruction at $D = 3$), $\operatorname{rank} E(\mathbb{Q}) = 0$, and $|E(\mathbb{Q})| = |E(\mathbb{F}_5)| = 8$ (only $\ell \in \{-1, 0, 1/2, 1, 2\}$).

4. **Theorem 4 (Unconditional All-$m$ Irreducibility of $n = 3$ Blocks):**
   $P_3^{(m-1, m+1)}(x)$ is irreducible over $\mathbb{Q}$ for all $m \ge 1$ ($\ell = m + 3 \ge 4$). Proved via Rational Root Theorem ($p \mid 3$) and four exact Runge consecutive-square sandwiches ($q_0 = 3, 3, 8, 10$) plus exhaustive finite check $1 \le q \le 9$. General remark: for every odd $n$, any rational root $p/q$ satisfies $p \mid n!!$.

5. **Theorem 5 (Unconditional All-Order Exclusion of Low-Meridional-Index Triads):**
   Without any external irreducibility preprint, no active triad exists for arbitrary unbounded $m_1, m_2$ when:
   - $m_1, m_2 > 0$ and $(n_1, n_2) \in \{(1,1),(1,2),(2,1),(1,3),(3,1),(2,2),(2,3),(3,2)\}$ (any $n_3 \ge 1$); or
   - $m_1 = 0$ and $(n_2, n_3) \in \{(1,1),(1,2),(2,1),(1,3),(3,1),(2,3),(3,2)\}$ (any $\ell_1 \ge 3$).

6. **Theorem 6 (2-Adic Newton Polygon Classification & Sharpened Markov Bound):**
   Classifies every block $B_{\ell, m}$ into $\mathcal{Z}_0$ (including even $n$ with $v_2(m) < v_2(n)$, which is already covered by Zhang--Cui Eq. (6), where the linear factor $(m' + n')x + m'$ reduces to $x + 1$ modulo 2), $\mathcal{Z}_\infty$ ($v_2(m) = v_2(n)$, unique pole of exact valuation $v_2(n) - v_2(\ell) \le -1$), or $\mathcal{Z}_{\mathrm{zero}}$ ($n$ even, $v_2(m) > v_2(n) \ge 1$, unique zero of exact valuation $v_2(m) - v_2(n) \ge 1$). Proves $|E_\infty| \ne 1$, two-pole valuation locking, and
   $$\frac{1}{2} \sum_{i \in E_\infty} \frac{1}{d_i} + \sum_{j \in E_0} \frac{1}{d_j} \ge 1,$$
   ruling out all-pole irrational triads and forcing $E_\infty = \emptyset$ in $(3,3,3)$, $(2,4,4)$, and $(2,2,4)$. Starting from Zhang--Cui Eq. (6), this package separates poles from zeros, determines the exact exceptional valuations, and derives the weighted bound above.

## Verifier Summary

- Command: `python3 -I -B verify_certificate.py` -> exit code `0`, **114 exact checks passed** (95 previous checks and 19 Revision 2 checks), and **16/16 Revision 2 negative controls rejected** (0 floats, pure stdlib `int`/`fractions.Fraction`).
- Fail-closed check: `python3 -I -B -O verify_certificate.py` -> exit code `2`.
- Adversarial negative controls verified: tight $(3,3,4)$ detuned triad ($\mathcal{C} = -\frac{64}{45} i\tau \ne 0$), even-parity triangle-violating $(3,3,6)$ triad ($\mathcal{C} = 0$ in all 3 slots), boundary sharpness at $m = 0$ for $n = 2$ ($\ell = 2$, $\Delta = 9$) and $n = 3$ ($\ell = 3$, $x = 1$), and tight two-pole matching on the proposer's inactive $(6,6,15)$ triad.

## Remaining Open Questions

- Full resolution of PC-91182 for arbitrary growing $(m_k, n_k)$ with $n_k \ge 4$ remains open. In particular, ruling out reducible blocks $P_n^{(m-1, m+1)}(x)$ with $n \ge 4$ (especially in $\mathcal{Z}_{\mathrm{zero}}$: even $n \ge 4$ with $v_2(m) > v_2(n)$) or proving an unconditional vanishing/exclusion of all remaining $(2,2,2)$, $(2,2,4)$, $(2,4,4)$, $(3,3,3)$, and rational-zero-type triads is needed for a complete negative proof.
