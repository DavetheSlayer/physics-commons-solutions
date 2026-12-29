# PC-91219 Revisions

## Revision 2 (2026-12-28)

Response to the maintainer review on OpenRSI-Foundation/physics-commons#11616.

### 1. Upper limits on the trial parameter — fixed

The previous statements allowed every trial value above a lower threshold, although `T(g; nu)` is defined only for `1 < nu < R(e^g)`. The following upper limits were added:

- Theorem 1(4), converse implication: `nu_0 <= nu < R(e^{g_1})`.
- Lemma 1 on `[g_a, g_b]`: `e^c <= nu' < R(e^{g_a})`. For a chain of cells, the bound at the left end of the first cell suffices.
- Lemma 2: `12/5 <= nu < R(48)`.
- Theorem 3B(1): `2.6445 <= nu < R(2)`; Theorem 3B(2): `2.662343 <= nu < R(14/5)`.

The verifier confirms the maintainer's counterexample: at `nu = 100`, `11 < T(log 9; nu) < 12` and `-6 < T(log 12; nu) < -5`. Applications to the true `mu` are unchanged because `mu = R(1) <= 3`, which is below every left-end bound used here.

### 2. Inflection barrier — weakened

The former claim that an inflection barrier for all two-point comparisons in the dip region lies in `[2.6428, 2.6445]`, and the claim that Couronne's bound is insufficient for every such comparison, are withdrawn. Theorem 3B now covers only pairs from the seven-point grid and pairs on the ray `x >= 14/5`, at the respective trial values. The bracket `(2.6428, 2.6445)` is retained only for the single fixed pair `(27/10, 3)`, whose ordering changes sign once. A drop at a pair from the seven-point grid for the true `mu` still implies `mu < 2.6445`.

### 3. Mixed-window gaps at `a >= 6.75` — weakened

Theorem 3A(2) now states only that `M_t intersect [6.75, inf)` has no internal hole. The broader claim excluding every hole is withdrawn. The verifier confirms that at the trial value `nu = 2.626 > 2.625`, `T(log 2; nu) >= 0.406985 > 0.406975 >= T(log 25/4; nu)`, with the contact weight for `x = 25/4` greater than `6.75`. This limits the old inference; it does not establish a hole for the true `mu`. Theorem 4, which treats the specific value `t = 7/16`, is unchanged apart from its heading.

### Verification changes

Added 5 positive Revision 2 checks and 5 negative controls. Replaced the exact `math.isqrt` call by an integer-only square root so that the verifier imports only `fractions` and `sys`.
