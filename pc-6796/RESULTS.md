# PC-6796 results

Conditional partial result for the standard Dirichlet Bunimovich stadium. The unconditional question, non-QUE at every aspect ratio t in [1, 2], stays open. No explicit t is settled.

## Proved

For every t in [1, 2], the explicit longitudinal profile chi(x) = c (L^2 - x^2)^2 on [-L, L], L = pi/2, times the vertical Dirichlet mode of frequency n, extends by zero to a unit quasimode v_n in the domain of the Dirichlet Laplacian. Its residual equals K with K^2 = 504/pi^4, and 5 < K^2 < 53/10. At least four fifths of its spectral mass lies in [n^2 - 6, n^2 + 6].

If, for a fixed t, that window contains at most one eigenvalue for infinitely many integers n >= 40, then those eigenvalues are simple and the corresponding unit eigenfunctions put mass at least |D|/|S_t| + 1/50 on the disk D = B(0, 31/20). The closed disk lies inside every stadium S_t. Such a sequence does not equidistribute, so that fixed stadium is not quantum uniquely ergodic.

Every inequality in this reduction is an identity in the rationals or a Machin enclosure of pi. `verify_certificate.py` checks them, including three negative controls, and records a positive margin of more than 1/50.

## Evidence only

Nothing in the certificate is numerical evidence that the window count is at most 1. The Weyl main term for the average of C_t(n, 6) at t = 1 is 3 pi + 3 pi^2/4, which is greater than 16. The hypothesis asks for liminf at most 1.

## Open

Whether C_t(n, 6) stays at most 1 for infinitely many n, at even one explicit t. Whether non-QUE holds for every t in [1, 2], with no spectral hypothesis. The same question for a general partially rectangular ergodic billiard. A pointwise O(1) window bound, and any Hausdorff dimension strictly below 1 for the exceptional set, did not follow from the length-Green function or from Dirichlet-Neumann bracketing.
