# Results Summary — Physics Commons PC-90880 (Issue #7305), Revision 2

**Problem:** `PC-90880` (*Finitely many anyon types, cone version*)  
**Contributor:** Haoyu Sun | SpaceX | | DavetheSlayer | solver  
**Status:** Partial progress, Revision 2 (2026-12-28; responds to the review on issue #7981, see `REVISIONS.md`). Main Task, Milestone 1, general Milestone 2, general Milestone 3, and missing step (1) of the entropy route remain **OPEN**.

## Theorems (with attribution)

1. **Theorem 1 (Finite-complement disjointness, cone-tail Haar-averaging separation, point-SOT countability criterion):** unchanged.
   - For any pure state $\omega$ and finite $S \subset \mathbb{Z}^2$, $\sigma_1 \simeq \sigma_2 \iff \sigma_1|_{\mathcal{A}_{S^c}} \simeq \sigma_2|_{\mathcal{A}_{S^c}}$, and inequivalence gives $\|(\psi_1 - \psi_2)|_{\mathcal{A}_{S^c}}\| = 2$.
   - For inequivalent irreducible $\sigma_1, \sigma_2$ on $\mathcal{H}_\omega$ agreeing with $\pi_\omega$ on $\mathcal{A}_{\Lambda^c}$, $\sup_{u \in U(\mathcal{A}_{\Lambda \cap B_R(0)^c})} \|\sigma_1(u) - \sigma_2(u)\| \ge 1$ for every $R \ge 0$.
   - Any point-SOT discrete family of cone-localised sectors with representatives on $\mathcal{H}_\omega$ is at most countable.

2. **Theorem 2 (Fixed-representative finite-region packing bound; corrected, conditional):**
   - Hypothesis now fixes **one representative state per sector**. If these are pairwise $\delta$-separated on a finite region $F$, the family has at most $(1 + 4(1 - N_F^{-1})/\delta)^{N_F^2 - 1}$ members ($N_F = d^{|F|}$), and $(1 + 4(1 - r^{-1})/\delta)^{r^2 - 1}$ on an $r$-dimensional support subspace. Standard Holevo–Fano bound for fixed representatives.
   - The original per-pair hypothesis is vacuous (it always holds with $\delta = 2$ on one site and would give $p' \le 8$ for every qubit system) and is withdrawn. The corrected statement assumes a bound rather than deriving detection at a bounded scale ratio: it does **not** address missing step (1) and establishes **no** threshold (former Part 3 withdrawn).

3. **Theorem 3 (Half-plane decay, wide-cone quasi-equivalence, known FDQC case):**
   - Every $\psi \in E_{\rm unif}(\omega)$ satisfies $\|(\psi - \omega)|_{\mathcal{A}_{H_{e, L}}}\| \le C_N (1 + L)^{-N}$ (unchanged).
   - **Weakened:** for every open cone of opening angle $\theta \in (\pi, 2\pi)$, $\pi_\psi|_{\mathcal{A}_{\Lambda^c}}$ and $\pi_\omega|_{\mathcal{A}_{\Lambda^c}}$ are **quasi-equivalent**; unitarily equivalent if both commutants are properly infinite (e.g. if $\pi_\omega(\mathcal{A}_{\Lambda^c})''$ is type III). The unconditional unitary-equivalence claim is withdrawn.
   - **Known** (#7305, *Known cases*, for the larger set $E(\omega)$): circuit images of product states have a single GNS class in $E_{\rm unif}(\omega)$; our quadrant proof is kept as an alternative argument.
   - **Corrected hypothesis:** states whose half-plane restrictions are **not quasi-equivalent** (disjoint) to those of $\omega$ violate $E_{\rm unif}(\omega)$ with norm 2; the `#6843` family diverges against $E_{\rm unif}(\omega)$ for every $N > 3$.

4. **Theorem 4 (Jones–Naaijkens bounds; known quantum-double counts):**
   - Elementary consequence of Jones' index theorem: $p' \le \lfloor(\mathcal{D}^2 + p_{\rm ab})/2\rfloor$, and $p' \le \lfloor(\mathcal{D}^2 + 3p_{\rm ab})/4\rfloor$ for integral quantum dimensions.
   - **Known:** $p'(D(G)) = \sum_{[g]} k(C_G(g)) = |G|^{-1}|\{\text{commuting triples}\}|$ is Levit–Shwartz, arXiv:2605.17171, Theorem 4.5 (and earlier work cited there); the sharp non-abelian bound $p'(D(G)) \le \frac{11}{32}|G|^2$ with equality iff $[G : Z(G)] = 4$ is their Corollary 5.12. Our proofs are kept as alternative arguments only.

5. **Theorem 5 (Pure-cut triviality; variant of Naaijkens–Ogata, arXiv:2102.07707, Theorem 4.5):**
   - Same type I splitting argument as Naaijkens–Ogata Theorem 4.5 (Corollary 4.8 for quasi-factorizable automorphisms). Our version adds finite multi-piece partitions whose infinite pieces lie in cone complements, an explicit $\mathbb{Z}^D$ statement, and the resulting $p'(\omega) = 1$ for 2D product-of-rows states (including `#6843`) and 3D product-of-layers states, plus an elementary FDQC light-cone argument.

## Exact Verification

- Script: `verify_certificate.py` (Python 3 stdlib only: `fractions.Fraction`, `sys`; exact rational arithmetic, no `math`, no timing output; refuses `-O` with exit code `2`).
- Command: `python3 verify_certificate.py > check_output.txt`
- Verdict: `ALL_CHECKS_PASSED` — **58 exact positive checks + 12/12 negative controls** (new: T2.4 per-pair loophole, T2.5 fixed-representative family size, T3.6 Bell-pair tracial restriction; N11 superseded per-pair Theorem 2, N12 superseded "contains all matrix algebras" step). Output is deterministic and reproduces byte for byte.
- `-O` guard: `python3 -O verify_certificate.py` exits with code `2`.
