# PC-91229 Results Summary

**Problem:** PC-91229 (Issue #10981) - *Does linear spherical-harmonic cutoff $\ell_{\max} = O(M)$ suffice for complete chiral $\mathrm{SO}(3)$ ACE/MACE separation of $M$-neighbor environments at correlation order $\nu_{\max} = M$?*

**Classification:** Certified **Partial progress**

## Proved Unconditional Theorems

1. **Theorem 1 (Exact Small-$M$ Classification and $M = 4$ Multilinear Matrix Separation):**
   - $\ell_{\max}^{\mathrm{crit}}(1) = 0$, $\ell_{\max}^{\mathrm{crit}}(2) = 1$, and **$\ell_{\max}^{\mathrm{crit}}(3) = 4$** exactly (strictly exceeding $M - 1 = 2$).
   - Proves the exact rational-coefficient polynomial identity on $S^2$:
     $$I_{234}(\hat{u}_1, \hat{u}_2, \hat{u}_3) = -\det(\hat{u}_1, \hat{u}_2, \hat{u}_3)\,(d_{12} - d_{13})(d_{12} - d_{23})(d_{13} - d_{23}),$$
     which vanishes if and only if $\{\hat{u}_1, \hat{u}_2, \hat{u}_3\}$ is achiral.
   - Proves unconditionally that the 10 simple-graph multilinear $S_4$-invariants $\{P_H : \emptyset \neq H \subseteq K_4\}$ separate all $S_4$-orbits of $4 \times 4$ real symmetric matrices via exact opposite-edge factorization and $P_{K_3}(A) - P_{K_{1,3}}(A) = -6(a-f)(b-e)(c-d)$, yielding single-shell $\mathrm{O}(3) \times S_4$ completeness at $\ell_{\max} = 6$.

2. **Theorem 2 (Single-Shell Linear Lower Bound, Bijection-Isolation Reduction, and Multi-Degree Constraint):**
   - Strengthens the lower bound $\ell_{\max}^{\mathrm{crit}}(M) \ge M - 1$ to **single-shell ($s = 1$)** environments for all $M \ge 2$ (and all $\nu_{\max} \ge 1$, even $\nu_{\max} = \infty$) using an exact rational-latitude configuration on $S^2$.
   - Proves the exact Bijection-Isolation Reduction $\ell_{\max}^{\mathrm{crit}}(M) \le (M - 1) + d_{\mathrm{sep}}(M)$ via $D_{\mathrm{shells}}(x) = \prod_a \prod_{i<j \in a}(1 - x_i \cdot x_j)$.
   - Proves the exact multi-degree structural constraint $\sum_{j=1}^M \lceil d_j / L \rceil \le M$ for every monomial of any $F \in \mathcal{A}_{\rho, M}(M, L)$.

3. **Theorem 3 (Unconditional Linear-Cutoff $\ell_{\max} = M$ Completeness on $S^1$ / Coplanar Environments):**
   - Coplanar ($\mathrm{rank} \le 2$) vs. rank-3 environments are separated at $(\nu, \ell_{\max}) = (3, 2)$ via $\det(\sum_j \hat{u}_j \hat{u}_j^T)$.
   - For every $M \ge 1$, degree-$\le M$ $\mathrm{SO}(2)$-invariant polynomials in $\{p_m : |m| \le M\}$ separate all $\mathrm{SO}(2) \times S_M$-orbits on $(S^1)^M$ (via self-inversiveness, Newton's identities, and the divisor-chain Bezout bound $|x| + \sum |y_j| + 1 \le M/2 + M/a \le M$).
   - For every $M \ge 1$, $\mathcal{A}_{\rho, M}(M, M)$ separates all $\mathrm{SO}(3) \times S_M$-orbits of single-shell coplanar environments with nonzero dipole $\mu_1 \neq 0$ (via the exact $\mathrm{O}(2)$ sign-locking bound $(c - b) + 2 \le M - 1 < M$).

4. **Theorem 4 (Sharp $r = 2$ Chiral-Frame Quadratic Upper Bound for All $M \ge 3$):**
   - Proves unconditionally for all $M \ge 3$ and all $\rho > 0$:
     $$\ell_{\max}^{\mathrm{crit}}(M) \le \left\lfloor \frac{8 M^2 - 19 M + 10}{2} \right\rfloor = 4 M^2 - \left\lceil \frac{19 M}{2} \right\rceil + 5,$$
     strictly improving Hordan et al. (2026: $9M^2 - 9M + 4$) by $> 2.25\times$ asymptotically (e.g. $1{,}415$ vs. $3{,}424$ at $M = 20$; $6{,}025$ vs. $14{,}044$ at $M = 40$; $24{,}845$ vs. $56{,}884$ at $M = 80$).

5. **Theorem 5 (Exact $\mathbb{Q}(\sqrt{5})$ Counterexample to Naive Multilinear Separation):**
   - Exhibits the exact pair $a = (0, 1, 2, 3-\sqrt{5}, -1+\sqrt{5})$ and $b = (0, 2, -1+\sqrt{5}, 1, 3-\sqrt{5})$ in distinct $D_5$-orbits with $P_S(a) = P_S(b)$ for all 32 subsets $S \subseteq \{0, 1, 2, 3, 4\}$, while $\sum_{g \in D_5} x_{g(0)}^2 x_{g(1)}^2$ separates them.

## Verification Certificate

- Verifier: `verify_certificate.py` (pure Python stdlib only; zero floats; deterministic stdout; fail-closed exit 2 under `-O`).
- Command: `python3 -I -B verify_certificate.py`
- Result: **15,370 exact checks passed** (15,340 theorem checks + 30 adversarial negative controls), runtime ~0.43 s.

## What Remains Open

The core asymptotic question - whether $\ell_{\max}^{\mathrm{crit}}(M) = O(M)$ or $\limsup_{M \to \infty} \ell_{\max}^{\mathrm{crit}}(M)/M = \infty$ on general rank-3 three-dimensional environments - remains open, with the unconditional bracket now narrowed to
$$M - 1 \le \ell_{\max}^{\mathrm{crit}}(M) \le 4 M^2 - \left\lceil \frac{19 M}{2} \right\rceil + 5 \qquad (M \ge 3),$$
and reduced via Theorem 2(2) to deciding whether the separate-degree separation threshold $d_{\mathrm{sep}}(M)$ for $\mathrm{SO}(3) \times S_{\mathbf{M}}$ on $(S^2)^M$ grows linearly or superlinearly in $M$.
