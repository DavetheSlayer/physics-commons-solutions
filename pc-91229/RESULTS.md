# PC-91229 Results Summary

**Problem:** PC-91229 (Issue #10981) - *Does linear spherical-harmonic cutoff $\ell_{\max} = O(M)$ suffice for complete chiral $\mathrm{SO}(3)$ ACE/MACE separation of $M$-neighbor environments at correlation order $\nu_{\max} = M$?*

**Classification:** **Partial progress**

## Relation to Earlier Submissions

The accepted submission [Nataliya Polikarpova, #12096](https://github.com/OpenRSI-Foundation/physics-commons/issues/12096), opened before this one, proves $M - 1 \le \ell_{\max}^{\mathrm{crit}}(M) \le 17M$ at correlation order $M$. The earlier submission [Qingyun Qian, #12075](https://github.com/OpenRSI-Foundation/physics-commons/issues/12075) reports the upper bound $36M$. Thus the general threshold has linear order. The results below begin with those not contained in #12096.

## Results

1. **Theorem 3 (Linear-Cutoff $\ell_{\max} = M$ Completeness on $S^1$ / Coplanar Environments):**
   - Coplanar ($\mathrm{rank} \le 2$) vs. rank-3 environments are separated at $(\nu, \ell_{\max}) = (3, 2)$ via $\det(\sum_j \hat{u}_j \hat{u}_j^T)$.
   - For every $M \ge 1$, degree-$\le M$ $\mathrm{SO}(2)$-invariant polynomials in $\{p_m : |m| \le M\}$ separate all $\mathrm{SO}(2) \times S_M$-orbits on $(S^1)^M$ (via self-inversiveness, Newton's identities, and the divisor-chain Bezout bound $|x| + \sum |y_j| + 1 \le M/2 + M/a \le M$; Lemma 3.1 constructs one rotation consistent with all phases).
   - For every $M \ge 1$, $\mathcal{A}_{\rho, M}(M, M)$ separates all $\mathrm{SO}(3) \times S_M$-orbits of single-shell coplanar environments with nonzero dipole $\mu_1 \neq 0$ (via the exact $\mathrm{O}(2)$ sign-locking bound $(c - b) + 2 \le M - 1 < M$).

2. **Theorem 1 (Exact Thresholds for $M = 1, 2, 3$ and $M = 4$ Multilinear Matrix Separation):**
   - $\ell_{\max}^{\mathrm{crit}}(1) = 0$, $\ell_{\max}^{\mathrm{crit}}(2) = 1$, and **$\ell_{\max}^{\mathrm{crit}}(3) = 4$** exactly (strictly exceeding $M - 1 = 2$).
   - Proves the exact rational-coefficient polynomial identity on $S^2$:
     $$I_{234}(\hat{u}_1, \hat{u}_2, \hat{u}_3) = -\det(\hat{u}_1, \hat{u}_2, \hat{u}_3)\,(d_{12} - d_{13})(d_{12} - d_{23})(d_{13} - d_{23}),$$
     which vanishes if and only if $\{\hat{u}_1, \hat{u}_2, \hat{u}_3\}$ is achiral.
   - Shows that the 10 simple-graph multilinear $S_4$-invariants $\{P_H : \emptyset \neq H \subseteq K_4\}$ separate all $S_4$-orbits of $4 \times 4$ real symmetric matrices via exact opposite-edge factorization and $P_{K_3}(A) - P_{K_{1,3}}(A) = -6(a-f)(b-e)(c-d)$, yielding single-shell $\mathrm{O}(3) \times S_4$ completeness at $\ell_{\max} = 6$. This does not determine $\ell_{\max}^{\mathrm{crit}}(4)$.
   - For the shell partition $(2, 1)$, not every configuration is achiral. The example $\hat{u}_1=(1,0,0)$, $\hat{u}_2=(3/5,4/5,0)$, $v=(2/7,3/7,6/7)$ is chiral and agrees with its mirror image on $\hat{u}_1\cdot\hat{u}_2$, $s_1$ and $s_2$. The invariant $\det(\mu_{1,1}, T^{(2)}(\widehat{U}_1)v, v)=((\hat{u}_2-\hat{u}_1)\cdot v)\det(\hat{u}_1,\hat{u}_2,v)$ has correlation order $3$ and cutoff $2$, and $\ell_{\max}^{\mathrm{crit}}(3)=4$ is unchanged.

3. **Theorem 2 (Single-Shell Linear Lower Bound, Bijection-Isolation Reduction, and Multi-Degree Constraint):**
   - Establishes the lower bound $\ell_{\max}^{\mathrm{crit}}(M) \ge M - 1$ already on **single-shell ($s = 1$)** environments for all $M \ge 2$ (and all $\nu_{\max} \ge 1$, even $\nu_{\max} = \infty$) using an exact rational-latitude configuration on $S^2$; the numerical lower bound itself is from the proposal #10981 and is also used in #12096.
   - Proves the exact Bijection-Isolation Reduction $\ell_{\max}^{\mathrm{crit}}(M) \le (M - 1) + d_{\mathrm{sep}}(M)$ via $D_{\mathrm{shells}}(x) = \prod_a \prod_{i<j \in a}(1 - x_i \cdot x_j)$, the same collision factor used in #12096.
   - Proves the exact multi-degree structural constraint $\sum_{j=1}^M \lceil d_j / L \rceil \le M$ for every monomial of any $F \in \mathcal{A}_{\rho, M}(M, L)$.

4. **Theorem 5 (Exact $\mathbb{Q}(\sqrt{5})$ Counterexample to Naive Multilinear Separation):**
   - Exhibits the exact pair $a = (0, 1, 2, 3-\sqrt{5}, -1+\sqrt{5})$ and $b = (0, 2, -1+\sqrt{5}, 1, 3-\sqrt{5})$ in distinct $D_5$-orbits with $P_S(a) = P_S(b)$ for all 32 subsets $S \subseteq \{0, 1, 2, 3, 4\}$, while $\sum_{g \in D_5} x_{g(0)}^2 x_{g(1)}^2$ separates them.

5. **Theorem 4 ($r = 2$ Chiral-Frame Quadratic Upper Bound, Smaller than $17M$ at $M = 4, 5, 6$):**
   - For every integer $M \ge 3$ and every $\rho > 0$,
     $$\ell_{\max}^{\mathrm{crit}}(M) \le \left\lfloor \frac{8 M^2 - 19 M + 10}{2} \right\rfloor = 4 M^2 - \left\lceil \frac{19 M}{2} \right\rceil + 5.$$
   - This bound is $31$, $57$, $92$ at $M = 4, 5, 6$, respectively, compared with $68$, $85$, $102$ from the bound $17M$ of [Nataliya Polikarpova, #12096](https://github.com/OpenRSI-Foundation/physics-commons/issues/12096). It is weaker than $17M$ for every $M \ge 7$ (for example $134$ versus $119$ at $M = 7$). Theorem 1 already settles $M = 3$. No sharpness is claimed for this bound.

## Verification Certificate

- Verifier: `verify_certificate.py` (pure Python stdlib only; zero floats; deterministic stdout; fail-closed exit 2 under `-O`).
- Command: `python3 -I -B verify_certificate.py`
- Result: **15,854 exact checks passed** (15,814 theorem checks + 40 adversarial negative controls).

## What Remains Open

The general asymptotic order is settled by [Nataliya Polikarpova, #12096](https://github.com/OpenRSI-Foundation/physics-commons/issues/12096): $M - 1 \le \ell_{\max}^{\mathrm{crit}}(M) \le 17M$, so $\ell_{\max}^{\mathrm{crit}}(M) = \Theta(M)$. The earlier submission [Qingyun Qian, #12075](https://github.com/OpenRSI-Foundation/physics-commons/issues/12075) reports $36M$. Questions not settled here include the optimal constants, the exact values of $\ell_{\max}^{\mathrm{crit}}(M)$ for particular $M \ge 4$, and the growth of the optimal cutoff on other restricted classes of environments.
