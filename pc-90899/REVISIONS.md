# PC-90899 Revision 2 (2026-12-28): point-by-point record

Review: @Schuture on OpenRSI-Foundation/physics-commons#8489 (2026-12-26). Both points are accepted; nothing is disputed.

## Point 1: credit Theorem 3 to Nadimpalli-Parham-Vasconcelos-Yuen. Verdict: fixed

**Check.** In arXiv:2311.09631v4, Theorem 18 reads: for an $(n+a)$-qubit QAC circuit of depth $d$ and size $s$ (number of multi-qubit gates) and an $a$-qubit auxiliary state $\psi$, $\mathbf{W}^{>k}[\Phi_{C,\psi}] \le O(s^2 2^{-k^{1/d}}) \cdot 2^a\|\psi\|_F^2$ for each $k \in [n+1]$. The proof first treats $a = 0$ (Theorem 21) via Lemma 22 (a circuit whose gates act on at most $\ell$ qubits has no weight above level $\ell^d + 1$, by a light-cone argument) and Lemma 23 (deleting $m$ CZ gates of width $\ge \ell$ costs $O(m^2/2^\ell)$), and then Proposition 29 (restricting $a$ inputs to $\psi$ multiplies high-degree weight by at most $2^a\|\psi\|_F^2$). Our Theorem 3 is the same argument: Part 1 is the single-gate error, Part 2 is the pure-state case of Proposition 29 at the operator level, and Part 3 is Theorem 18 with $\psi = |0^a\rangle\langle 0^a|$ and $s = G$.

**Changes.**
- proof.md: new "Prior work and attribution" section; Section 3 retitled "Explicit-Constant Re-derivation of the Bounded-Ancilla Bound of Nadimpalli-Parham-Vasconcelos-Yuen" with an attribution note; Part 3 relabelled "Explicit-constant form of [1, Theorem 18]". The only addition claimed is the explicit constant $6$ in $\mathbf{W}^{>k}[\Phi_{\mathcal{E}}] \le 6G^2 2^{a-\lfloor (k-1)^{1/d}\rfloor}$.
- The Parity correlation bound in Theorem 4(1) is now labelled an explicit-constant form of [1, Theorem 33].
- RESULTS.md and the issue claim say the same. Verifier label `POS-10` updated.

## Point 2: narrow the other headline claims. Verdict: fixed (Theorem 6 claim withdrawn as a reduction and restated as a reformulation; Theorem 5 narrowed)

**Theorem 6.** The maintainer is right: by orthonormality of the Pauli basis, for every $N$ of degree $\le D$, $\|M - N\|_{2,\mathrm{norm}}^2 = \mathbf{W}^{>D}[M] + \|T_D M - N\|_{2,\mathrm{norm}}^2$, so the best low-degree approximation is the Pauli truncation and $\mathsf{AP}(d,c)$ is the conjecture with constants rearranged. Theorem 6 is renamed **Proposition 6 (Pauli-truncation reformulation)**; the claims "Exact Conditional Reduction Theorem" and "isolates the minimal ancilla-independent lemma" are withdrawn. The earlier equivalence with Parity lower bounds, Gretta-Gupta-Joshi arXiv:2604.02793 Theorem 1.1 ($\mathrm{QLMN}(\gamma) \iff \mathrm{PARITY}_n \notin \mathrm{QAC}(\Theta(d), \tilde\Theta(\gamma(d,n)))$), is cited. New checks: `POS-19` (exact Pythagoras on an explicit $8\times 8$ operator), `NEG-13` (no degree-$\le 1$ competitor on a 25-point grid beats the truncation; the minimum is attained only at the truncation).

**Theorem 5.** arXiv:2512.14643 Section 2.4 explains that gate deletion by fan-in fails with ancillae, using the depth-$2$ read-once DNF (TRIBES) circuit with $s+1$ ancillae, whose layer-$2$ gate has fan-in $O(n/\log n)$ but is activated with constant probability. Our $\mathrm{AND}_a\circ\mathrm{OR}_r$ is the read-once CNF version ($\mathrm{AND}_a\circ\mathrm{OR}_r(x) = 1 - \mathrm{OR}_a\circ\mathrm{AND}_r(\bar x)$). Theorem 5 is now described as exact closed forms for this family (spectrum, influence, block weights, the ratio $R(a,r)$), not as a new barrier; the same section of [8] also proves $O(\log n)$ total influence for all depth-$2$ circuits, which covers the concentration of this family up to constants. New checks: `POS-20` (brute-force duality, activation probability $(1-2^{-r})^a$ and equal influence), `POS-21` (block tail $\le 2/b_0!$ at $a = 2^r$), `NEG-14` (rejects the fan-in-only activation estimate $2^{-a}$).

**Other headline wording.** Theorem 2(3) is now "Depth-1 case of quantum LMN" (was "Unconditional resolution"); "five unconditional theorems" is removed from proof.md, RESULTS.md and the issue; the structural-diagnosis paragraph is rewritten (no "intrinsic" $2^a$ loss; the miscited "[2, 3]" is now [2], without restating bounds not re-checked).

## Verifier

`21/21` positive checks and `14/14` negative controls, exact arithmetic only (math/time imports and the timing line removed). Rerun byte-identical to `check_output.txt`; `python3 -O` exits `2`.
