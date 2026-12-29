# REVISIONS -- PC-90885 (issue #8596)

## Revision 2 (2026-12-28)

Reply to the needs-changes review by @Schuture (2026-12-26). Each point was re-derived independently before editing.

### Point 1 -- Theorem 6(2): regimes did not cover all cases

- **Maintainer:** A zero at a nucleus of a homonuclear molecule with inequivalent sites (for example linear H$_3$), or of a degenerate homonuclear ground state with unequal nuclear densities, falls in neither Regime I nor Regime II; and the $L^{3/2}$ claim for every codimension $\ge 2$ zero with $k = 1$ is not covered by Theorem 5 when the quadratic form has rank 1.
- **Verdict: fixed (claim narrowed).**
- **What changed:** Theorem 6 is renamed "Conditional criterion and case split" ("Exact" and "sharp" dropped). The nuclear-zero case (Case I, formerly Regime I) makes no assumption on the charges: by Theorem 2(1) some other nucleus has $\rho_\Psi(\mathbf{R}_B) \ge P^4/(3\pi N^2)$, and Theorem 2(3) excludes $M = 1$. In Case II (off-nuclear) the $L^{3/2}_{\mathrm{loc}}$ conclusion is kept only for first-order zeros whose quadratic form has rank 2 or 3; for rank 1 and for higher-order zeros no local conclusion is claimed.
- **Checks:** `P22` (Theorem 2 pigeonhole on linear H$_3$, a degenerate H$_4$-type pattern and heteronuclear data; Case I assignment), `N16` (old heteronuclear rule leaves linear H$_3$ unclassified), `N17` (isolated zero of $h_1^2 + h_2^4 + h_3^4$ has a rank-1 $Q_2$ and $v_P^{(0)} \equiv 0$).

### Point 2 -- Theorem 3(2): statement too broad

- **Maintainer:** For $U = \mathbb{R}^3 \setminus \{\mathbf{p}\}$ the boundary is $\{\mathbf{p}\}$, so the statement would prove the whole conjecture; the argument only covers sets that separate $\mathbb{R}^3$.
- **Verdict: fixed.**
- **What changed:** Theorem 3(2) now requires $U$ non-empty and open with non-empty exterior $\mathbb{R}^3 \setminus \overline{U}$, as the maintainer suggested. The proof is written out: $\mathcal{Z}_\Psi$ has empty interior (unique continuation), so $\partial U \subset \mathcal{Z}_\Psi$ would split $\mathbb{R}^3 \setminus \mathcal{Z}_\Psi$ into the two non-empty open sets $U \setminus \mathcal{Z}_\Psi$ and $E \setminus \mathcal{Z}_\Psi$, contradicting Theorem 3(1). The listed examples (hyperplane, sphere, closed surface via Jordan-Brouwer, infinite circular cylinder) all satisfy the condition. The proofs of (3) and (4) are also written out.
- **Checks:** `P21` (ball, half-space, solid cylinder: interior, boundary and exterior witnesses), `N15` ($U = \mathbb{R}^3 \setminus \{\mathbf{p}\}$: exterior empty, complement of the point connected).

### Point 3 -- Theorem 4(2) structural claim and Theorem 5 for $k \ge 2$

- **Maintainer:** Non-separation alone does not exclude a zero segment or ray on the molecular axis; Theorem 5 for $k \ge 2$ integrates a pointwise Taylor expansion over the other electrons without a uniform estimate where they approach the zero.
- **Verdict: weakened (both claims withdrawn as unconditional statements).**
- **Theorem 4(2):** the claim that off-nuclear zeros of an $SO(2)$-invariant density must be isolated axis points or isolated coaxial circles is withdrawn. Only the exclusion of perpendicular planes, coaxial cylinders and closed surfaces stays, as a special case of Theorem 3(2). Check `N18`: $x^2 + y^2$ is $SO(2)$-invariant, vanishes on the whole axis, and has connected positivity set.
- **Theorem 5:** restricted to first-order zeros ($k = 1$), where only first derivatives are needed. The proof now uses the a.e. gradient bound $|\nabla\Psi(\mathbf{x})| \le C_1 e^{-\gamma_1|\mathbf{x}|}$ (Fournais et al. 2008, Eqs. (1.7)-(1.8)) and dominated convergence to identify $\frac{1}{2}\operatorname{Hess}\rho_\Psi(\mathbf{r}_0)$ with the Gram matrix $C$, and proves $v_P \notin L^{3/2}_{\mathrm{loc}}$ for rank 2 or 3 on a cone where $Q_2 \ge a|\mathbf{h}|^2$. The earlier rank-2 argument integrated $r_\perp^{-3}$ along the whole null line, where the remainder is not controlled; the cone argument replaces it. For $k \ge 2$, the harmonic sum-of-squares structure and the spherical-average identity are stated only under the explicit unproved uniformity hypothesis (U$_k$). Checks `P23`, `P24`, and `N19` (exact model $h^2/(|s|+|h|)$: pointwise degree 2, integrated order 3).

### Other changes

- Theorem 4(1) credited as already implied by Fournais et al. (2008), Theorem 1.2.
- "Unconditional", "exact", "sharp", "complete" and "100%" wording removed where a claim changed; reference list no longer says "all opened and verified".
- Verifier: 24/24 positive checks, 19/19 negative controls (was 20 and 14). `python3 -O` exits with code 2.

### Not resolved

- Hypothesis (U$_k$) for $k \ge 2$ is unproved.
- First-order zeros whose quadratic form has rank 1 remain without a local obstruction.
- Whether a nuclear zero (Case I) can occur for $N \ge 3$ remains open.
