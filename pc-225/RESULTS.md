# PC-225 results

## Proved

Under the registered tree-level moment model at epsilon = 1/100 and alpha' M_s^2 = 2, with the additional forward sum-rule equality E[y^8] = 1/10 from Noumi-Tokuda equation (4.17) at n = 3, every feasible nonnegative measure satisfies

```
C = 1/50 + E[K] >= -29434789509769229/300000000000.
```

That rational is about -98115.9650325641. The greatest integer lower bound it yields is -98116.

The three-moment record, which drops E[y^8] = 1/10, is the integer -104626, with continuous minimum about -104625.6118372029. The new rational is larger than that entire enclosure by more than 6509. The integer -98116 improves -104626 by 6510.

The equality E[y^8] = 1/10 is the next case of the same forward identity that the registered model already imposes at n = 0, 1, 2. It is not a new Regge assumption.

## Evidence only

A floating-point dual search, with a forced residual margin of 30 on a grid of 4001 energies and even spins through 400, produced the weights that were then frozen as rationals. On that grid the sampled residual meets the margin. This search is not part of the proof. The exact program proves nonnegativity of the frozen residual and nothing about uniqueness or sharpness.

A coarser grid with margin 5 looked safe in floating point and was not. Exact evaluation found a negative valley near spin 144. That candidate was discarded. The surviving dual is the one in verify_certificate.py.

## Open

Light-particle loops are untouched. The support of the measure still starts at y = 1/100. The naive loop bound of Noumi-Tokuda section 6.3, and the question left open by Caron-Huot and Tokuda of a general bound on the finite remainder, are unchanged.

Forward moments n >= 4, the rest of the crossing tower, and the partial-wave cap Im a_J <= 1 are not used. The three-moment relaxation itself remains solved by Han at about -104625.6118; this note does not improve that relaxation.

No ultraviolet amplitude is constructed.

## Verifier

Command: `python3 -I -B verify_certificate.py`

The program uses only the standard library modules sys and fractions. It exits 0 and prints the report in check_output.txt. A second run matched that file byte for byte. Under `python3 -I -B -O` it exits 2 before any proof work.

The report records 181 spins, 275 Bernstein leaves, a positive spin tail from J = 362, agreement of two N_18 constructions, agreement of two kernel expansions on 4 samples, one Bernstein engine acceptance, one Bernstein engine rejection, and 6/6 negative controls rejected.
