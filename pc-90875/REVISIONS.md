# Revisions - PC-90875 (issue #7986)

## Revision 2 (2026-12-28), response to review by @Schuture

**Point 1 - Theorem 4(c)(2) and the string-operator part of 4(c)(3): fixed.**
The reviewer is right. In $W(\gamma_1)^\dagger W(\gamma_2)$ the factor $D_e^\dagger D_e = I$ of an edge shared by both paths cancels, so path-independence says nothing about it. Counterexample (checked exactly, `verify_certificate.py` check 11 and NC11): $G = A_5$, $L = 3$, $\gamma_1 = (1,1) \to (2,1) \to (3,1) \to (3,2)$, $\gamma_2 = (1,1) \to (2,1) \to (2,2) \to (3,2)$, phase $\lambda(t) = i$ for one fixed 3-cycle $t$ and $\lambda = 1$ otherwise on the shared first edge, trivial factors elsewhere: path-independent, not a scalar, $\lambda$ not a character. Corrected statement (`proof.md`, Theorem 4(c)(2)-(3)): for a path-independent pair, $\tilde\lambda_e$ is a 1D character for every $e \in \gamma_1 \triangle \gamma_2$ (a scalar for $A_5$); if the symmetric differences of path pairs on which $W$ is path-independent cover every edge of $\gamma$, then $W(\gamma)$ is a product of characters (a scalar for $A_5$). Theorem 4(c)(1) (stabilizers) is unchanged. Updated in `proof.md`, `RESULTS.md` and the issue text.

**Point 2 - attribution of Theorem 5(a): fixed.**
Confirmed by reading issue #7240: its 'Best known result' section gives the $\ell$-fold subdivision map, its formula in the matrix-element basis, and the one-round scheme (copy $\alpha$, teleport $j$, then create entangled pairs controlled by $\alpha$). Theorem 5(a) now attributes these to #7240 and claims only the explicit register layout (now written out: everything fits in $M_t, Q_t$ with $q = K d_{\max}^2$), the depth count $4+4$, and $q = 125$ for $A_5$ (check 13).

**Point 3 - Theorem 5(b): narrowed.**
The reviewer is right: the centre-insertion step had no register layout fitting the received boundary registers, the four new edge labels and the teleportation workspace into $q \le |G|^2$, and the dyadic refinement did not handle $L - 1$ not a power of two (for $L = 4$ the spacing 3 halves to spacings 2 and 1; a $1 \times 2$ plaquette has no centre vertex; NC12). Rather than supply a new layout, Theorem 5(b) now cites Lu, Lessa, Kim, Hsieh, *PRX Quantum* **3**, 040337 (2022), arXiv:2206.13527 (reference [5] of #7240) for $R(L) = O(\log L)$, as stated in #7240. The explicit protocol and the $q \le |G|^2$ claim are withdrawn.

**Other changes.** Overclaims softened ("proved from first principles", "fully rigorous", "explicit ... protocol"); proofs are labelled as self-checked. Verifier output no longer contains wall-clock timing. Verifier: 13 positive checks, 12/12 negative controls, exit 0; `python3 -O` exits 2.
