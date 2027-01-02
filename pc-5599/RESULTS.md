# PC-5599 results

Partial result only. Whether a Laplace eigenfunction sequence on a negatively curved manifold can charge a closed geodesic remains open.

## Proved

On a closed manifold of constant sectional curvature `-1`, every semiclassical measure that is symmetric under `xi -> -xi` gives each directed closed geodesic mass at most `1/4`. Real eigenfunctions have this symmetry, and so does every eigenfunction of a simple eigenvalue, because it is a complex phase times a real eigenfunction. The partner orbit in the opposite direction is always a different orbit of the geodesic flow, and it carries the same mass.

On a surface, equality to `1/4` holds if and only if the measure is one quarter on the orbit, one quarter on its reversal, and one half Liouville. That measure saturates the entropy bound. It is not known to be semiclassical. Dyatlov's conjecture that the entropy is always strictly above half the Liouville value would exclude it, and is not proved here.

On a closed surface with curvature pinched between `-Lambda^2` and `-lambda^2`, the same symmetry yields

```
mu(gamma) <= Lambda / (2 (Lambda + lambda)).
```

In constant curvature this is `1/4`. If the pinching deteriorates, the right-hand side approaches `1/2` and is no longer a universal improvement on one half. The algebraic form of both bounds, the saturation identities, and the `SL(2)` fact that reversal preserves the expanding eigenvalue are checked with exact rational arithmetic (120 checks, 39 negative controls).

## Evidence only

The cat-map examples recalled by Nonnenmacher show that weight `1/2` on a periodic orbit does occur for some quantized Anosov maps. They are not Laplace eigenfunctions on a manifold. They are the reason the factor one half in the entropy bound is not improved here.

## Open

- Whether any semiclassical measure of the Laplacian satisfies `mu(gamma) > 0`.
- Whether a complex eigenfunction in a multiple eigenvalue can exceed weight `1/4` on one directed orbit in constant curvature.
- Dyatlov's conjecture that the entropy is always strictly larger than `(d - 1)/2` on a hyperbolic manifold.
- The higher-dimensional equality case: weight exactly `1/4` forces equality in Ruelle's inequality, and this note identifies the complement with Liouville measure only on surfaces.
- Arithmetic quantum unique ergodicity already gives weight `0` for Hecke eigenfunctions on congruence surfaces. That theorem is not re-proved, and it does not cover a general negatively curved metric.
