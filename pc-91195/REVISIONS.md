# REVISIONS: PC-91195 (issue #12169)

## Revision 2 (2026-12-28)

Response to the review comment https://github.com/OpenRSI-Foundation/physics-commons/issues/12169#issuecomment-8176749135.

### 1. Theorem 3(3) and the shared cages of Theorem 2(2): weakened (withdrawn)
- **Review:** The cage witness works on only one side of a shared cage, and no unit cage vector gives both neighbouring spins zero energy at both $u_+$ and $u_-$.
- **Check:** Confirmed with exact arithmetic. For the cage at $(\frac34,0,\frac7{10})$, $(\frac{15}{17},0,-\frac8{17})$ gives $\frac{1152293}{1149200}>1$ for the first spin and $\frac{395173}{1149200}<1$ for the second. If a unit vector worked for all four cases, its squared norm would have to be less than $\frac1{100}$.
- **Change:** Theorem 3(3) and its Peierls proof are withdrawn. Theorem 2(2) now describes the previous vectors as one-sided witnesses, records the obstruction for shared cages along both axes, and retains only the local confinement and spin-spin inequalities. No replacement 2D construction is proposed.

### 2. Theorem 4(1): weakened
- **Review:** At fixed $\sigma=\frac1{10}$, each copied bit is recovered incorrectly with probability about $0.0095$, so the inversion probability tends to zero.
- **Check:** Confirmed. In the exact-encoding model, the probability that two independent posterior samples of a copied bit disagree is about $0.00948$; the paper proves the lower bound $\frac1{972}$ by exact estimates.
- **Change:** The proof now specifies the auxiliary law: standard Gaussian bonds, transition width $\delta_n=\frac1{100n}$, a multilinear extension of $f$, and noise $\sigma_n=\frac1{40n}$. It proves inversion with probability at least $\frac{117}{200}$. The resulting LSI constant is $1/C_n$ with $C_n=\Theta(n^2)$. The former uniform-in-$N$ LSI claim is withdrawn. Lemma 4.2 shows that, for this additive encoding, making the copied bits reliably readable forces the LSI constant to tend to zero.

### 3. Theorem 4(2): weakened (withdrawn)
- **Review:** An explicit embedding with wires, routing and bounds on all stray interactions is missing. A straight wire along $x$ puts a neighbouring spin $\frac13$ from an $x$-cage. Worst-case configurations also do not settle a question about equilibrium draws of $R$.
- **Check:** Confirmed. At distance $\frac13$, the wire spin and the $x$-cage interact with positive energy for all bond lengths at most $\frac{101}{100}$.
- **Change:** Theorem 4(2) is withdrawn, including both the $c_4=\Theta(n)$ variant and the $K\times K$ block variant. Theorem 2(1) retains only isolated gadgets.

### Verification
The verifier passes 195 positive checks (94 previous and 101 new) and 23 negative controls (7 previous and 16 new).
