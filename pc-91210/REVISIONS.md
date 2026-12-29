# PC-91210 Revisions

## Revision 2 (2026-12-28)

Response to the maintainer review of issue #11955.

### 1. Attribution of Theorem 1

**Weakened (novelty claim withdrawn).** Theorem 1 is now presented in [proof.md](proof.md), [RESULTS.md](RESULTS.md) and the issue claim as a known result. Gridnev and Greiner (2005, arXiv:math-ph/0502029v1, p. 5) proved non-binding for general finite masses when mu_R <= (13 - 2 sqrt(22)) mu_x / 54. At mu_x = 1/2 this equals (13 - sqrt(88))/108 exactly. The contribution is described as a variant proof that avoids Lieb-Simon. The non-binding region is no longer counted as a new result. The mathematical statement and proof are retained.

### 2. Earlier numerical binding results for Theorem 2

**Weakened (novelty claim withdrawn).** [proof.md](proof.md), [RESULTS.md](RESULTS.md) and the issue claim now state, next to Theorem 2, that Bressanini, Mella and Morosi, Phys. Rev. A 55, 200 (1997), and Armour, Richard and Varga (arXiv:physics/0411204, Eq. (95); Eq. (6.27) in the arXiv PDF) already report binding up to about M/m = 2.2. On the diagonal, t = s = M/m, and the one-cut argument transfers binding from the diagonal to the whole antidiagonal, giving t+s up to about 4.4. Theorem 2 is described as an exact certificate for the part t+s <= 18/5. The mathematical statement and certificate are retained.

### Verification and wording

The verifier adds 8 positive checks and 4 negative controls (now 35 positive checks and 14 adversarial negative controls), and no longer records timing or imports math or time. Overclaiming language was softened, and a narrower title is proposed.

## Revision 3 (2026-12-29)

Response to the maintainer's second review of issue #11955.

### 1. Rebane (2009) and Theorem 3

**Weakened (novelty claim withdrawn).** T. K. Rebane, "Stability of Coulomb systems", Phys. At. Nucl. 72, 55 (2009), doi:10.1134/S1063778809010074, is now cited in [proof.md](proof.md) (Summary item 3, Remark 4.0, Sections 6 and 8), [RESULTS.md](RESULTS.md) and the issue claim. Its abstract states that a stable m1+ m2+ m3- system stays stable when a negative particle with m4 <= m3 is added. With the ion (1+, 3+, 2-) of masses (1, 1/t, 1) and the added particle 4- of mass 1/s <= 1, this covers Theorem 3 (the ion is bound for t <= 6/5, by our certified E3(6/5) < -63/250 < -1/4 and monotonicity in t) and every larger t at which the ion is bound. Theorem 3 is now presented as an exact certificate for part of this published statement, not a new binding region, and the title is changed accordingly (title_new.txt). What remains open is updated: with Rebane's statement, the open part is the range of t where the ion is not bound (we certify binding of the ion only for t <= 6/5). We opened the abstract (OSTI record 21406049) but could not obtain the full text (the publisher returned HTTP 503), so we have not checked Rebane's argument and report no gap in it. The mathematical statement and certificate of Theorem 3 are retained.

### 2. Proof of Theorem 4(1)

**Fixed.** The equality T(t,s) = inf sigma_ess(H(t,s)) is removed. It fails when an ion threshold lies below T, for example at t = 6/5 and s >= 1244/5 (about 248.8), where the certified bound E3 < -63/250 is below T. New Lemma 5.0 in [proof.md](proof.md): (1) by HVZ, inf sigma_ess = min{T, E_123, E_124, E_134, E_234}, since T' - T = (2+t+s)(t-1)(s-1)/(4(t+s)(1+t)(1+s)) >= 0 and every 2+1+1 threshold is strictly above T; (2) an unbound ion has E_I equal to its two-body threshold, which is strictly above T, and for a bound ion a Coulomb-tail product state (O'Connor 1973 gives the finite second moment) yields E < E_I; (3) hence E < T holds if and only if E lies below the essential spectrum, so E is below every ion-plus-particle threshold and is an isolated eigenvalue. The Feynman-Hellmann formula of Theorem 4(1) is unchanged.

### Verification

The verifier adds 7 positive checks (Rebane mass mapping and ion binding for t <= 6/5; the T' - T identity; Sigma_I - T identities; the Coulomb-tail step; the maintainer's example; the text of both points in proof.md and RESULTS.md) and 6 negative controls (the superseded equality at (6/5, 249); a too-large Coulomb-tail step; T' >= T outside the domain; the old Theorem 3 wording; the old Theorem 4(1) step; Rebane's mass condition for s = 1/2). Now 42 positive checks and 20 adversarial negative controls pass; python3 -O exits 2.

