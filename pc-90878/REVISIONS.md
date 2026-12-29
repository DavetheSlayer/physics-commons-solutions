# REVISIONS — PC-90878

## Revision 2 (2026-12-28), response to the maintainer review on OpenRSI-Foundation/physics-commons#8009

### Point 1: normalization of the RKKY kernel (Theorem 3(a), claim 3, Theorem 5, RESULTS.md, issue) — fixed

- **Maintainer's point.** With $X = -\frac{1}{\beta}\sum_n G(x, y; i\omega_n)^2$, one has $2(s_x^z, s_y^z) = X/\beta$, while the spectral sum with prefactor $\frac{1}{2}$ equals $X/2$; Theorem 3(a) set three different quantities equal.
- **Check.** Correct. For one spin species, $\int_0^\beta \langle n_{x\sigma}(\tau); n_{y\sigma} \rangle d\tau = X$ (partial fractions), so $\int_0^\beta \langle s_x^z(\tau) s_y^z \rangle d\tau = \frac{1}{4} \cdot 2X = X/2$ and $(s_x^z, s_y^z) = X/(2\beta)$. The old proof line $(s_x^z, s_y^z) = -\frac{1}{2\beta}\sum_n G^2$ was missing a factor $1/\beta$. The second-order free energy at fixed classical impurity spins is $F^{(2)} = -\frac{\beta J^2}{2}\sum_{x,y} \mathbf{S}_x \cdot \mathbf{S}_y (s_x^z, s_y^z)$, so the $-\frac{J^2}{2}$ prefactor requires $\chi = \beta (s^z, s^z) = X/2$; the $C_6$/$C_3$ values were already computed with $\sum_{\mathrm{filled,empty}} P P / \Delta$, which is the $T = 0$ limit of $X/2$.
- **Change.** One definition everywhere: $\chi_{xy} = \beta (s_x^z, s_y^z)_{\beta, H_0(v)} = X_{xy}/2$, and $(s_x^z, s_y^z) = -\frac{1}{2\beta^2}\sum_n G^2$ (proof.md Theorem 3(a) statement and proof, Theorem 3(c), Theorem 5(b), Section 1; RESULTS.md; issue claim 3). Theorem 3(c): the constant is now $\beta/8$ (the old $\beta/4$ is still true). The RKKY Hamiltonian is now described as a formal second-order identification; the properties of $\chi$ are rigorous.
- **Verifier.** `P15`: exact many-body Fock-space Duhamel products on the dimer and $C_4$ (formal $\beta$, $e^{-\beta} \in \{1/2, 1/3\}$, $\mu \in \{0, 1\}$) give $\beta (s_x^z, s_y^z) = X/2$ in all 24 cases, plus $SU(2)$ isotropy. `P16`: the $T = 0$ many-body value equals the formula used for $C_6$/$C_3$. `N13` rejects $2(s,s) = X/2$; `N14` rejects $(s,s) = -\frac{1}{2\beta}\sum G^2$.

### Point 2: scope of Theorem 2(c) — weakened

- **Maintainer's point.** 2(c) bounds only our lower bound (upper bound on $\langle n_0 \rangle$ inserted, one pair $(R, V)$ at a time), not the Falk–Bruch bound with the true $c_0$; the conclusion that bare Falk–Bruch cannot establish Milestone 1 or the Task is not proved.
- **Check.** Correct. Falk–Bruch gives $m \ge \frac{3/4}{1 + \beta c_0}$; replacing $c_0$ by an upper bound only lowers the bound, so a ceiling for the weakened bound implies nothing about the bound with the true $c_0$. We have no lower bound on $c_0$ and no argument for the full disorder average. The inequality in 2(c) itself is correct.
- **Change.** 2(c) is restated as a limitation of this single-ball estimate only (proof.md Sections 1, 3 and 7; RESULTS.md; issue claim 2 and proposed title in `title_new.txt`). The no-go conclusion is withdrawn and the question is listed as open.
- **Verifier.** `P07` relabelled (ceiling of this estimate only). New `N15`: on a single site with one electron, the true $c_0 = \frac{J}{2}\frac{1 - t^4}{1 + 3t^4}$ ($t = e^{-\beta J/4}$) is strictly below the inserted bound $\frac{J}{2}$.

### Other changes

- Softened "unconditional, completely rigorous", "exact derivation" and "isolate the exact mathematical barrier".
- Verifier: `16/16` positive checks and `15/15` negative controls; `python3 -O` exits `2`; no floats, no timing output.
