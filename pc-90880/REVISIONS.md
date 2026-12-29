# Revisions — PC-90880 (solution issue #7981)

## Revision 2 (2026-12-28, America/Chicago)

Response to the review by @Schuture on issue #7981 (2026-12-26). Each point was checked independently before editing.

### Point 1 — Theorem 2(1) per-pair representatives (verdict: correct; fixed and weakened)

- Check: for an irreducible $\sigma$, $\mathcal{H}_\sigma \cong \mathbb{C}^{N_F} \otimes \mathcal{K}$ with $\mathcal{A}_F$ acting on the first factor, so normal states of $\sigma$ restrict to every density matrix on $F$. Choosing orthogonal pure states on one site for each pair gives $\delta = 2$ for any family, and the old bound would give $p' \le (1 + 2(1 - 1/d))^{d^2 - 1} = 8$ for $d = 2$. The old proof silently used one $\rho_i$ per sector.
- Change: the hypothesis now fixes one representative per sector (proof.md, Theorem 2 and Remark 2.1). The theorem is presented as a conditional packing lemma. The claims that it addresses missing step (1) and that it establishes an exact scale-ratio threshold are withdrawn, and former Part 3 is deleted. Holevo–Fano part relabelled as the standard bound for fixed representatives.
- Verifier: T2.4 (per-pair hypothesis holds for K = 9 on one qubit), T2.5, negative control N11.

### Point 2 — Theorem 3(2) unitary equivalence (verdict: correct; weakened)

- Check: the hyperfinite II$_1$ factor contains every $M_{2^n}(\mathbb{C})$ and is finite, so "contains all matrix algebras" does not give proper infiniteness; the original step was invalid. Bratteli–Robinson Cor. 2.6.11 gives only quasi-equivalence.
- Change: Theorem 3(2) now concludes quasi-equivalence; unitary equivalence is stated only under the extra hypothesis that both commutants are properly infinite (e.g. $\pi_\omega(\mathcal{A}_{\Lambda^c})''$ of type III). The translation-invariant route was not pursued. Theorem 3(4) hypothesis changed from "not unitarily equivalent" to "not quasi-equivalent (disjoint)", which is what the norm-2 argument needs. Theorem 3(3) is unaffected (it only uses quasi-equivalence and the type I Factorization Lemma).
- Verifier: T3.6 (Bell-pair restriction is tracial), negative control N12.

### Point 3 — known results (verdict: correct; reattributed)

- arXiv:2605.17171 (Levit–Shwartz) opened: Theorem 4.5 is $|\operatorname{Irr}(D(G))| = \sum_{[g]} k(C_G(g)) = |G|^2 P_3(G)$; Corollary 5.12 is $P_3(G) \le (p^3 + p^2 - 1)/p^5$ for non-abelian $G$, i.e. $11/32$ for even order, with equality iff $G/Z(G) \cong C_p \times C_p$. This covers Theorem 4(2)-(3) including the equality case.
- Issue #7305, *Known cases*: "For a product state ... (and any finite-depth circuit image thereof), even $E(\omega)$ with unrestricted $C_{N,r}$ contains only the vacuum GNS representation." This covers Theorem 3(3).
- arXiv:2102.07707 (Naaijkens–Ogata) opened: Theorem 4.5 is the type I splitting argument (reference representation quasi-equivalent to $\pi_\Lambda \otimes \pi_{\Lambda^c}$ implies trivial sector theory), with Corollary 4.8 for quasi-factorizable automorphisms.
- Change: all three are presented as known in proof.md (attribution paragraph, Theorem 3(3), Theorem 4 attribution note, Theorem 5 "Relation to Naaijkens–Ogata" with what our version adds), RESULTS.md and the issue body. "Proved from first principles" and similar wording removed. A new issue title is proposed in the reply (the title itself must be changed by hand).

### Other

- Verifier: wall-clock timing removed; 58 positive checks + 12 negative controls; deterministic output; `-O` exits 2.
