# PC-91210 Revisions

## Revision 2 (2026-12-28)

Response to the maintainer review of issue #11955.

### 1. Attribution of Theorem 1

**Weakened (novelty claim withdrawn).** Theorem 1 is now presented in [proof.md](proof.md), [RESULTS.md](RESULTS.md) and the issue claim as a known result. Gridnev and Greiner (2005, arXiv:math-ph/0502029v1, p. 5) proved non-binding for general finite masses when mu_R <= (13 - 2 sqrt(22)) mu_x / 54. At mu_x = 1/2 this equals (13 - sqrt(88))/108 exactly. The contribution is described as a variant proof that avoids Lieb-Simon. The non-binding region is no longer counted as a new result. The mathematical statement and proof are retained.

### 2. Earlier numerical binding results for Theorem 2

**Weakened (novelty claim withdrawn).** [proof.md](proof.md), [RESULTS.md](RESULTS.md) and the issue claim now state, next to Theorem 2, that Bressanini, Mella and Morosi, Phys. Rev. A 55, 200 (1997), and Armour, Richard and Varga (arXiv:physics/0411204, Eq. (95); Eq. (6.27) in the arXiv PDF) already report binding up to about M/m = 2.2. On the diagonal, t = s = M/m, and the one-cut argument transfers binding from the diagonal to the whole antidiagonal, giving t+s up to about 4.4. Theorem 2 is described as an exact certificate for the part t+s <= 18/5. The mathematical statement and certificate are retained.

### Verification and wording

The verifier adds 8 positive checks and 4 negative controls (now 35 positive checks and 14 adversarial negative controls), and no longer records timing or imports math or time. Overclaiming language was softened, and a narrower title is proposed.
