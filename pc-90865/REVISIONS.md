# REVISIONS - PC-90865 (issue #8026)

## Revision 2 (2026-12-28)
Response to the review by @Schuture on OpenRSI-Foundation/physics-commons#8026.

### Point 1 - credit the problem statement #7210 (verdict: fixed)
- Read #7210. Remark 3 gives $T_1T_2 = -T_2T_1$, $\Theta^2 = (-1)^{N_e}$, $\Theta T_a\Theta^{-1} = -T_a$, the fourfold degeneracy in the $(1,1)$ sector, the allowed twofold levels in the sectors $(1,-1)$, $(-1,1)$, $(-1,-1)$ and the room for $D = 6$. Remark 1 gives $\langle X\rangle = (-1)^k\langle X^\dagger\rangle$ for $\Theta\psi \propto \psi$, which is the diagonal step of Theorem 2(2). The Milestone 1 paragraph states the PH-symmetrized Moore-Read origin of $V_1 = 1$, $V_3 = 1/3$.
- proof.md: new Section 1.1 (credit and list of what is new); credit notes in Theorem 1 and in the diagonal step of Theorem 2; "explains Milestone 1" replaced by a consistency remark crediting #7210.
- RESULTS.md and issue: credit section/paragraph; Theorem 1 and 2 rows separate the credited parts from the new parts.
- Stated as new only: the relations with $R$ and $\mathcal{I}$, the character and sector-dimension formulas, the divisibility by $4$ in $X \oplus Y$ and $8$ on non-TRIM orbits with the consequences for $D \equiv 2 \pmod 4$ and $D = 2$, the off-diagonal decay bound, Theorems 3-5 and Corollary 6.
- Removed "unconditional" from the headline wording (Theorem 2(2) and Corollary 6 assume (G)).

### Point 2 - Theorem 4(2), $N$-dependent kernel and the $u_3^+$ condition (verdict: weakened; kernel condition fixed)
- The effective pair kernel depends on $N$. We did not prove convergence to an $N$-independent kernel or transfer of (G) and (S). Theorem 4(2) is now a finite-$N$ operator identity:
  $H_3(w_3) = \frac{1}{2L^4}\sum w_3^-(\rho_1\rho_2\rho_3 - \rho_3\rho_2\rho_1) = \frac{i}{L^4}\sum w_3^-\,\sin(q_1\times q_2/2)\,\bigl(\rho(-q_3)\rho(q_3) - \rho(q_2)\rho(-q_2) + \rho(-q_1)\rho(q_1)\bigr)$, with $w_3^-(q_1,q_2,q_3) = \frac12(w_3(q_1,q_2,q_3) - w_3(q_3,q_2,q_1))$, and an explicit $N$-dependent $V_{\mathrm{eff},N}$.
- Withdrawn: "Milestone 2 at $k = 3$ collapses/is completely reduced to $k = 2$" (Theorem 4(2), Corollary 6, RESULTS.md, issue), "explaining Milestone 1's $V_1 = 1$, $V_3 = 1/3$ reduction", and "$k \ge 4$ is the sharp threshold".
- Kernel condition corrected: the old text attached the identity to $u_3^+(q_3,q_2,q_1) = u_3^+(q_1,q_2,q_3)$. For such a kernel $\sum u(\rho_1\rho_2\rho_3 - \rho_3\rho_2\rho_1) = 0$ after relabelling $q_1 \leftrightarrow q_3$; only the antisymmetric part contributes. (The previous certificate check P10 already used an antisymmetric kernel; only the text was wrong.)
- Exact checks on $N_e = 4$ ($\dim 70$, $\mathbb{Q}(\zeta_{16})$): P15 (generic complex kernel: $\Theta H^\dagger\Theta^{-1} = -\sum w\rho_3\rho_2\rho_1$; symmetric kernel: commutator sum $= 0$ while the forward sum is non-zero), P16 (the finite-$N$ identity for an antisymmetric $C_4$-invariant kernel on three $C_4$-orbits of triples, plus Hermiticity and $\Theta$-symmetry), N13 (for a symmetric kernel, $(H + \Theta H^\dagger\Theta^{-1})/2 = 0$ exactly).

### Other changes
- verify_certificate.py: removed the `time` import and timing output; N8 message no longer claims a "sharp threshold"; summary now 16/16 positive and 13/13 negative.
- Theorem 3: noted that it is an exact torus form of the standard fact that only odd relative angular momenta act on spin-polarized fermion pairs.

### Still open
- Convergence of $V_{\mathrm{eff},N}$ to an $N$-independent kernel with many-body error control transferring (G) and (S).
- The full PC-90865 problem and Milestone 1.
