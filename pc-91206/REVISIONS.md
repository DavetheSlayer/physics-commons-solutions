# REVISIONS: PC-91206

## Revision 2 (2026-12-28)

Response to the review by @Schuture on issue #12162.

1. **Theorem 2, part 3: whole interval. Fixed.**
   The previous certificate evaluated the area second derivative only at $s=7.85, 7.9, 7.95$ and the shape second derivative only at $s=7.9$. The verifier now bounds both integrands over the entire interval $s\in[7.7812,8.0000]$ at every grid point, using polynomial expressions in $\omega=B/(1+B)$ and Bernstein coefficients. It certifies $\partial_{AA}S\le-0.006165<0$ and $\partial_{xx}S=\partial_{yy}S\le-0.036405<0$ throughout that interval. This also proves uniqueness of the triangular maximiser.

2. **Strip bound for the shape second derivative. Fixed.**
   Added a lemma to the proof of Theorem 2. Where every real distance to the lattice is at least $1/8$, $|Z_x/Z|<9$ and $|Z_{xx}/Z|<58$, giving an integrand bound of 602. Where the real distance to a lattice point is less than $1/8$, rescaled expressions in which the singular factors cancel give an integrand bound below 113. The original bound 2000 is therefore retained, and so is the quadrature error. Separate uniform bounds on $Z_x/Z$ and $Z_{xx}/Z$ do not hold near the complex zeros of the continued squared distance; the proof records this and handles those points with the combined expression.

3. **Scope of Theorems 3 and 4. Weakened (wording).**
   Narrowed the title, claim summary, section headings and descriptions to identical scaled-cluster splitting at every site and pure weight modulation at fixed sites. The text now states that displacements of sites within a supercell and site-dependent splittings remain open.
   Proposed title: [Partial progress] PC-91206: Bravais moduli reduction, certified local optimality, C_square < C_triangle, identical scaled-cluster splitting, and pure weight modulation

**Additional correction.** Theorem 2, part 2 previously said that the shape integrand vanishes to eighth order $O(r^8)$ at the pole. The estimates for $F'(B)$ and $F''(B)$ were overstated by four orders. The integrand vanishes as $O(r^4)$, and this order is sharp in directions with $\beta\ne0$. Its value at the pole is still zero, so the certificate is unchanged.

**Verifier.** Added 17 positive checks and 8 negative controls, for a total of 65 positive checks and 16 negative controls. Removed the timing output and the imports of math and time; factorial is now computed directly, so repeated runs give identical output.
